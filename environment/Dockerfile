# hash:sha256:ab99e52dbc0178d67aa7407397b86093ad5bb03509ef95e4379b33927214be80
ARG REGISTRY_HOST
FROM $REGISTRY_HOST/codeocean/miniconda3:25.3.0-3-python3.12.10-ubuntu22.04

ARG DEBIAN_FRONTEND=noninteractive
ARG GIT_ASKPASS
COPY git-ask-pass /

RUN pip install -U --no-cache-dir \
    biopython==1.88 \
    pandas==3.0.5
