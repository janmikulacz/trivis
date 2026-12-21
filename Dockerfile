# TriVis (IROS 2024) - headless reproduction of the paper's performance evaluation
# (Tables I and II: visibility regions on 34 Iron Harvest maps, TriVis vs CGAL 5.6 TEA/RSA vs VisiLibity1).
#
# Build:
#   docker build -t osrr/janmikulacz__trivis:demo .
# Run the default demo (TriVis, CGAL-TEA-CE, CGAL-TEA-CI on all 6 x 34 x 1000 query points;
# CGAL-RSA-CE/CI and VisiLibity1 on the first 100 points per map and point set), about 3 h on 3 CPUs (most of it CGAL crash restarts):
#   docker run --rm osrr/janmikulacz__trivis:demo
# Options (environment variables):
#   SLOW_MAX_POINTS=1000   run RSA and VisiLibity1 on all points too (the paper's full protocol; several hours)
#   FAST_MAX_POINTS=1000   points per map for TriVis and CGAL-TEA (default 1000)
#   TRIVIS_WORK=/out       keep raw outputs and CSVs in a mounted folder (default: a temporary folder)
#   POINT_SETS="In"        only some query-point sets (Table II uses In; C1 then reports the missing sets as FAIL)
#   SKIP_TESTS=1           with TRIVIS_WORK from an earlier run: only re-evaluate the existing raw outputs
# Other entry points: docker/run_examples.sh (the README examples, PDFs written to $TRIVIS_WORK).
FROM ubuntu:24.04

ARG DEBIAN_FRONTEND=noninteractive
# Ubuntu 24.04 ships CGAL 5.6, Boost 1.83, Cairo 1.18, CMake 3.28 (paper: CGAL 5.6, Boost 1.82, GCC 12.3, CMake 3.28).
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential cmake libcgal-dev libgmp-dev libmpfr-dev \
        libboost-program-options-dev libboost-system-dev libboost-filesystem-dev libboost-log-dev \
        libcairo2-dev ca-certificates curl openssl unzip bzip2 \
    && rm -rf /var/lib/apt/lists/*

# Python environment for the authors' results script (performance/results/process1.py needs datatable 0.11.1).
ARG MICROMAMBA_VERSION=2.0.5-0
ENV MAMBA_ROOT_PREFIX=/opt/mamba
COPY conda/datatable.yml /tmp/datatable.yml
RUN curl -fsSL -o /usr/local/bin/micromamba \
        "https://github.com/mamba-org/micromamba-releases/releases/download/${MICROMAMBA_VERSION}/micromamba-linux-64" \
    && chmod 755 /usr/local/bin/micromamba \
    && micromamba create -y -n datatable -f /tmp/datatable.yml \
    && micromamba clean -a -y && rm /tmp/datatable.yml

COPY . /opt/trivis
WORKDIR /opt/trivis

# Build with at most 3 parallel jobs (upstream build.bash uses make -j8).
ENV TRIVIS_BUILD_TRIVIS_PLUS=1 TRIVIS_BUILD_EXAMPLES=1 TRIVIS_BUILD_PERFORMANCE=1
RUN mkdir -p build-Release && cd build-Release \
    && cmake -DCMAKE_BUILD_TYPE=Release .. && make -j3

# Benchmark dataset (34 maps derived from Iron Harvest, 3 MB). The server omits the intermediate
# certificate, so fetch it from the CA (AIA URL), check it against the system roots, and use it only for this download.
RUN curl -fsSL -o /tmp/geant.cer http://crt.harica.gr/HARICA-GEANT-TLS-R1.cer \
    && openssl x509 -inform der -in /tmp/geant.cer -out /tmp/geant.pem \
    && openssl verify -CAfile /etc/ssl/certs/ca-certificates.crt /tmp/geant.pem \
    && cat /etc/ssl/certs/ca-certificates.crt /tmp/geant.pem > /tmp/bundle.pem \
    && curl -fsSL --cacert /tmp/bundle.pem -o /tmp/maps.zip \
        https://imr.ciirc.cvut.cz/uploads/Downloads/trivis_performance_dataset.zip \
    && unzip -o -q /tmp/maps.zip -d data/maps \
    && rm /tmp/geant.cer /tmp/geant.pem /tmp/bundle.pem /tmp/maps.zip

# Query points (6 sets x 1000 per map, seed 42) and CDT meshes, as in performance/gen_points_all.bash.
RUN cd performance && bash gen_points_all.bash > /dev/null && ls ../data/points | wc -l

RUN useradd -m -u 1000 -s /bin/bash trivis 2>/dev/null || useradd -m -s /bin/bash trivis
USER trivis
CMD ["bash", "/opt/trivis/docker/run_demo.sh"]
