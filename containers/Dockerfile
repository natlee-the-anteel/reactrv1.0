# REACTR runtime image. Base manifest digest is pinned for reproducible rebuilds.
FROM mambaorg/micromamba:2.10.0@sha256:e1476182cd40eb1f7c0cfae4adec9bfd78f3d7f05c61368306abfdc8939c1198

LABEL org.opencontainers.image.title="REACTR" \
      org.opencontainers.image.description="REACTR comparative-genomics runtime and offline validation profile" \
      org.opencontainers.image.licenses="MIT"

ENV ENV_NAME=reactr \
    MAMBA_ROOT_PREFIX=/opt/conda \
    PATH=/opt/conda/envs/reactr/bin:$PATH \
    PYTHONDONTWRITEBYTECODE=1 \
    PYTHONUNBUFFERED=1

WORKDIR /opt/reactr
COPY --chown=$MAMBA_USER:$MAMBA_USER . .

RUN micromamba create --yes --name reactr --file workflow/envs/controller.yaml \
    && micromamba run --name reactr python -m pip install --no-cache-dir -r dev/requirements-dev.txt \
    && test -x /opt/conda/envs/reactr/bin/primersearch \
    && rm -rf /opt/conda/envs/reactr/share/EMBOSS/jemboss \
    && find /opt/conda/pkgs -type d -path '*/share/EMBOSS/jemboss' -prune -exec rm -rf {} + \
    && test ! -e /opt/conda/envs/reactr/share/EMBOSS/jemboss \
    && test -z "$(find /opt/conda/pkgs -type d -path '*/share/EMBOSS/jemboss' -print -quit)" \
    && micromamba clean --all --yes

USER $MAMBA_USER
WORKDIR /opt/reactr
CMD ["bash"]
