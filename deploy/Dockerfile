FROM mambaorg/micromamba:2.3.3@sha256:e583f8e151fd1ebbc78b05cf4feb37ddbb518892dbabf6c0c03ea8ad613bc519 AS builder

USER root
RUN apt-get update && apt-get install -y --no-install-recommends \
      build-essential ca-certificates curl libbz2-dev zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*
COPY deploy/linux-64.lock /tmp/pathosv.lock
RUN micromamba create -y -p /opt/pathosv/runtime --file /tmp/pathosv.lock \
    && micromamba clean --all --yes
RUN mkdir -p /opt/pathosv /tmp/pathosv-build \
    && cd /tmp/pathosv-build \
    && curl -fsSL --retry 3 -o python.tgz https://www.python.org/ftp/python/2.7.18/Python-2.7.18.tgz \
    && echo "da3080e3b488f648a3d7a4560ddee895284c3380b11d6de75edb986526b9a814  python.tgz" | sha256sum -c - \
    && tar -xf python.tgz \
    && cd Python-2.7.18 \
    && ./configure --prefix=/opt/pathosv/legacy-python --without-ensurepip \
    && make -j4 && make install \
    && cd .. \
    && curl -fsSL --retry 3 -o manta.tar.bz2 https://github.com/Illumina/manta/releases/download/v1.6.0/manta-1.6.0.centos6_x86_64.tar.bz2 \
    && echo "ae19b1b934cf5bb605dfb58b29e8e2b843cb469ec5ff12441ca3d9d39179abf4  manta.tar.bz2" | sha256sum -c - \
    && mkdir /opt/pathosv/manta \
    && tar -xf manta.tar.bz2 -C /opt/pathosv/manta --strip-components=1 --exclude='*/share/demo' \
    && rm -rf /tmp/pathosv-build

FROM mambaorg/micromamba:2.3.3@sha256:e583f8e151fd1ebbc78b05cf4feb37ddbb518892dbabf6c0c03ea8ad613bc519
ARG PATHOSV_REVISION
LABEL org.opencontainers.image.title="PathoSV" \
      org.opencontainers.image.authors="Xin Li Lab, Shanghai Institute of Nutrition and Health, CAS" \
      org.opencontainers.image.source="https://github.com/xlilab/PathoSV" \
      org.opencontainers.image.revision="${PATHOSV_REVISION}"
ENV PATHOSV_REVISION=${PATHOSV_REVISION} \
    PATH="/opt/pathosv/runtime/bin:/opt/pathosv/legacy-python/bin:/opt/pathosv/manta/bin:${PATH}" \
    PYTHONDONTWRITEBYTECODE=1
COPY --from=builder /opt/pathosv /opt/pathosv
WORKDIR /opt/pathosv/app
COPY pathosv.py annotation_files.sha256 LICENSE CITATION.cff ./
COPY src/ src/
COPY ref_dir/ ref_dir/
RUN /opt/pathosv/runtime/bin/python -c 'import numpy, pandas' \
    && configManta.py --version && samtools --version \
    && /opt/pathosv/runtime/bin/python pathosv.py tissues
ENTRYPOINT ["/opt/pathosv/runtime/bin/python", "/opt/pathosv/app/pathosv.py"]
