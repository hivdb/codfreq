# Runs on the architecture of the computer that builds the image, because it only
# downloads. The other stages compile only cutadapt, and only for arm64, so a Mac can
# build for both architectures.
FROM --platform=$BUILDPLATFORM mambaorg/micromamba:2 AS programs
USER root
ARG TARGETARCH
COPY programs/ /tmp/programs/
# The sysroot has files for compilers, 480 MB that nothing here uses
RUN case "$TARGETARCH" in amd64) platform=linux-64;; arm64) platform=linux-aarch64;; *) exit 1;; esac && \
    micromamba create --yes --platform $platform --prefix /opt/programs --file /tmp/programs/main.yml && \
    micromamba create --yes --platform $platform --prefix /opt/ivar --file /tmp/programs/ivar.yml && \
    rm -rf /opt/programs/*-conda-linux-gnu /opt/ivar/*-conda-linux-gnu

FROM python:3.13-slim AS py_builder
# cutadapt has no wheel for arm64
RUN apt-get update && apt-get install --yes --no-install-recommends gcc libc6-dev
COPY --from=ghcr.io/astral-sh/uv:0.11 /uv /usr/local/bin/uv
ENV UV_PROJECT_ENVIRONMENT=/opt/codfreq UV_PYTHON_DOWNLOADS=never UV_LINK_MODE=copy UV_COMPILE_BYTECODE=1
WORKDIR /codfreq
COPY pyproject.toml uv.lock README.md LICENSE ./
RUN uv sync --frozen --no-dev --no-install-project
COPY . .
RUN uv sync --frozen --no-dev --no-editable

FROM python:3.13-slim
ENV LANG="C.UTF-8" \
    PATH="/opt/codfreq/bin:$PATH:/opt/programs/bin:/opt/ivar/bin"
RUN apt-get update && \
    apt-get install --yes --no-install-recommends awscli jq zip && \
    rm -rf /var/lib/apt/lists/*
COPY --from=programs /opt/programs/ /opt/programs/
COPY --from=programs /opt/ivar/ /opt/ivar/
COPY --from=py_builder /opt/codfreq/ /opt/codfreq/
WORKDIR /app
COPY bin/align-all-s3 bin/align-all-local /app/bin/
