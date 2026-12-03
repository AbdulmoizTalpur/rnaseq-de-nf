FROM mambaorg/micromamba:2.10.0-ubuntu24.04

LABEL org.opencontainers.image.title="rnaseq-de-deseq2" \
      org.opencontainers.image.description="R 4.4 + Bioconductor DESeq2, tximport, ashr, and R Markdown reporting container for rnaseq-de-nf" \
      org.opencontainers.image.version="1.0.0" \
      org.opencontainers.image.licenses="MIT"

USER root

RUN apt-get update && \
    apt-get install -y --no-install-recommends \
        procps \
        fonts-dejavu-core && \
    rm -rf /var/lib/apt/lists/*

USER $MAMBA_USER

COPY --chown=$MAMBA_USER:$MAMBA_USER environment.yml /tmp/environment.yml

RUN micromamba install -y -n base -f /tmp/environment.yml && \
    micromamba clean --all --yes && \
    rm -f /tmp/environment.yml

ENV PATH="/opt/conda/bin:${PATH}" \
    MAMBA_DOCKERFILE_ACTIVATE=1

USER root
RUN chmod -R a+rX /opt/conda
USER $MAMBA_USER

WORKDIR /workspace
