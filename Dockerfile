# Release build requires the tested wheel as a separate, explicit BuildKit context:
# docker build --build-context wheel=./dist -t viralscan:3.0.0rc1 .
# The main context contains only this file, .dockerignore and the committed lock.
# Base: miniforge3 26.7.2-0 (Ubuntu 24.04); the previous digest was Ubuntu 20.04 (EOL) and failed the image scan.
FROM condaforge/miniforge3@sha256:569afc65b5338d35e276adf9a860025cd37a677659d19dcb71fc1d4c2063a94e

LABEL maintainer="emma.vonk@hotmail.nl" \
      version="3.0.0rc1" \
      description="ViralScan — viral load quantification from single-cell RNA-seq"

COPY environment.explicit.txt /tmp/environment.explicit.txt
RUN mamba create --yes --name viralscan --file /tmp/environment.explicit.txt \
    && mamba clean --all --force-pkgs-dirs --yes

SHELL ["conda", "run", "-n", "viralscan", "/bin/bash", "-c"]
RUN --mount=type=bind,from=wheel,source=.,target=/tmp/dist,ro \
    python -m pip install --no-deps /tmp/dist/*.whl \
    && python -m pip check \
    && viralscan doctor --profile full

WORKDIR /data
ENTRYPOINT ["conda", "run", "--no-capture-output", "-n", "viralscan", "viralscan"]
CMD ["--help"]
