# Release build requires the tested wheel as a separate, explicit BuildKit context:
# docker build --build-context wheel=./dist -t viralscan:1.0.0rc1 .
# The main context contains only this file, .dockerignore and the committed lock.
# 26.9.4-0 multi-arch index (Ubuntu 24.04, built 2026-10-24). The previous pin was a 2024-06 Ubuntu 20.04
# image; grype reports that distro as end of life. Refresh: docker buildx imagetools inspect condaforge/miniforge3:<tag>.
FROM condaforge/miniforge3@sha256:63d72eadf0ab73ee63bad8f5cfdfe1754530415b4aeba99e466e9a6f77ceec95

LABEL maintainer="m.d.manurung@lumc.nl" \
      version="1.0.0rc1" \
      description="ViralScan — viral load quantification from single-cell and experimental bulk RNA-seq"

# Security updates for the base layers (PLAN REL-11, IMAGE-CVE-01): the Ubuntu libbrotli1, apt, libapt-pkg6.0t64, libc6, libc-bin,
# login and passwd debs (CVE-2026-136270, CVE-2026-150246) and the Miniforge base-env Python and py-rattler (bundled rust zip crate),
# neither of which the locked viralscan env replaces.
RUN apt-get update \
    && apt-get install -y --only-upgrade libbrotli1 apt libapt-pkg6.0t64 libc6 libc-bin login passwd \
    && rm -rf /var/lib/apt/lists/*

# Fail fast on non-x86_64 builds: environment.explicit.txt and tchem below are linux-64/x86_64 only (PKG-2).
RUN [ "$(uname -m)" = "x86_64" ] || { echo "ERROR: ViralScan Docker image requires linux/amd64 (x86_64), got $(uname -m)" >&2; exit 1; }

# tchem v0.1.0 (Tussl-Co/TusslChemistry, Apache-2.0), the chemistry second opinion `run` needs to confirm a 3'
# library (PLAN TCHEM-SOURCE-01). No conda package exists. The digest is the release's published .sha256 for
# this asset, copied here on 2026-11-26; the build never trusts a digest it downloaded. The archive's LICENSE and
# NOTICE stay in /opt/tchem. Barcode lists are not bundled: mount them and set VIRALSCAN_TCHEM_WHITELISTS
# (docs/installation.md).
RUN python -c "import urllib.request; urllib.request.urlretrieve('https://github.com/Tussl-Co/TusslChemistry/releases/download/v0.1.0/tchem-v0.1.0-x86_64-unknown-linux-musl.tar.gz', '/tmp/tchem.tar.gz')" \
    && echo "9112e5018c26868317fa6547490094b59915927ef1482bb361f0b60ce5fe488e  /tmp/tchem.tar.gz" | sha256sum -c - \
    && mkdir -p /opt/tchem \
    && tar -xzf /tmp/tchem.tar.gz -C /opt/tchem --strip-components=1 \
    && ln -s /opt/tchem/bin/tchem /usr/local/bin/tchem \
    && rm /tmp/tchem.tar.gz \
    && tchem --version

COPY environment.explicit.txt /tmp/environment.explicit.txt
RUN conda install --yes --name base 'python>=3.14.11,<3.15' 'py-rattler>=0.28.1' \
    && mamba create --yes --name viralscan --file /tmp/environment.explicit.txt \
    && mamba clean --all --force-pkgs-dirs --yes

SHELL ["conda", "run", "-n", "viralscan", "/bin/bash", "-c"]
RUN --mount=type=bind,from=wheel,source=.,target=/tmp/dist,ro \
    python -m pip install --no-deps /tmp/dist/*.whl \
    && python -m pip check \
    && viralscan check env --profile full

WORKDIR /data
ENTRYPOINT ["conda", "run", "--no-capture-output", "-n", "viralscan", "viralscan"]
CMD ["--help"]
