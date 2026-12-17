# ==============================================================================
# Plantmatics Cross-Platform HPC & Cloud Container Image (Docker / OCI)
# Supports headless batch monograph runs and SSH-tunneled remote GUI studio attach.
# ==============================================================================
FROM ghcr.io/prefix-dev/pixi:0.41.4-noble AS builder

WORKDIR /opt/plantmatics
COPY pixi.toml pyproject.toml LICENSE NOTICE CITATION.cff main.py ./
COPY config ./config
COPY packaging/manifests ./packaging/manifests
COPY packaging/licenses ./packaging/licenses
COPY plantmatics ./plantmatics
COPY tools ./tools
COPY gui/public/tutorial_assets ./gui/public/tutorial_assets

RUN pixi install --environment default \
    && pixi run install-github-r \
    && pixi clean cache -y

FROM ubuntu:24.04 AS runtime

LABEL org.opencontainers.image.title="Plantmatics" \
      org.opencontainers.image.description="Universal vascular-plant systematics platform (Python 3.12 + R 4.5 + GDAL + FastAPI)" \
      org.opencontainers.image.source="https://github.com/Plantatsrophe/Plantmatics" \
      org.opencontainers.image.licenses="AGPL-3.0-only"

ENV DEBIAN_FRONTEND=noninteractive \
    PLANTMATICS_ROOT=/opt/plantmatics \
    PLANTMATICS_APP_FLAVOR=core \
    PATH="/opt/plantmatics/.pixi/envs/default/bin:/usr/local/sbin:/usr/local/bin:/usr/sbin:/usr/bin:/sbin:/bin" \
    OMP_NUM_THREADS=1 \
    OPENBLAS_NUM_THREADS=1

RUN apt-get update && apt-get install -y --no-install-recommends \
      ca-certificates libgl1 libglib2.0-0 libgomp1 \
    && rm -rf /var/lib/apt/lists/* \
    && useradd -m -u 10001 -s /bin/bash plantmatics

COPY --from=builder --chown=plantmatics:plantmatics /opt/plantmatics /opt/plantmatics

USER plantmatics
WORKDIR /opt/plantmatics
EXPOSE 8765

HEALTHCHECK --interval=30s --timeout=5s --start-period=15s --retries=3 \
  CMD python -c "import urllib.request; r=urllib.request.urlopen('http://127.0.0.1:8765/api/v2/health', timeout=3); assert r.status==200"

ENTRYPOINT ["python", "-u", "/opt/plantmatics/main.py"]
CMD ["serve-gui", "--host", "0.0.0.0", "--port", "8765"]
