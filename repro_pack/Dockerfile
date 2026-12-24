# =============================================================================
#  CosmoSpace — spatial (3D) three-body KAM certificates v1.6.0
#  one-command reproduction pack
#
#  Build & run (2 lines):
#      docker build -t cosmospace-kam-repro-v1.6.0 .
#      docker run --rm cosmospace-kam-repro-v1.6.0
#
#  Zenodo record: 10.5281/zenodo.25607159
#  GitHub:        https://github.com/cosmooslee/three-body-hht6-kam
# =============================================================================
FROM python:3.11-slim

LABEL org.opencontainers.image.title="CosmoSpace three-body KAM v1.6.0 reproduction pack"
LABEL org.opencontainers.image.description="Independent re-check of the v1.6.0 spatial (3D) three-body KAM certificates (Zenodo 10.5281/zenodo.25607159)"
LABEL org.opencontainers.image.authors="Dongkeun Lee (CosmoSpace Inc.)"
LABEL org.opencontainers.image.source="https://github.com/cosmooslee/three-body-hht6-kam"
LABEL org.opencontainers.image.licenses="CC-BY-4.0"

ENV PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1 \
    PIP_NO_CACHE_DIR=1 \
    PIP_DISABLE_PIP_VERSION_CHECK=1

WORKDIR /repro

COPY requirements.txt ./
RUN pip install --no-cache-dir -r requirements.txt

COPY . .
RUN chmod +x verify_all.sh

# Extra args are passed through: docker run --rm cosmospace-kam-repro-v1.6.0 --spectra all
CMD ["bash", "verify_all.sh"]
