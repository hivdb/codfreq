FROM python:3.13-alpine AS builder
RUN apk add gcc make g++ zlib-dev bzip2-dev xz-dev linux-headers ncurses-dev curl-dev coreutils

FROM builder AS samtools_builder
ARG SAMTOOLS_VERSION=1.17
RUN wget -O /tmp/samtools.tar.bz2 "https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2" && \
    tar -xjC /tmp -f /tmp/samtools.tar.bz2 && \
    cd /tmp/samtools-${SAMTOOLS_VERSION} && \
    ./configure --prefix=/usr/local/samtools && \
    make && make install

FROM builder AS minimap2_installer
ARG MINIMAP2_VERSION=2.26
RUN wget -O /tmp/minimap2.tar.bz2 "https://github.com/lh3/minimap2/releases/download/v${MINIMAP2_VERSION}/minimap2-${MINIMAP2_VERSION}_x64-linux.tar.bz2" && \
    tar -xjC /tmp -f /tmp/minimap2.tar.bz2 && \
    mv /tmp/minimap2-${MINIMAP2_VERSION}_x64-linux /usr/local/minimap2

FROM builder AS py_builder
COPY --from=ghcr.io/astral-sh/uv:0.11 /uv /usr/local/bin/uv
ENV UV_PROJECT_ENVIRONMENT=/opt/codfreq UV_PYTHON_DOWNLOADS=never UV_LINK_MODE=copy UV_COMPILE_BYTECODE=1
WORKDIR /codfreq
COPY pyproject.toml uv.lock README.md LICENSE ./
RUN uv sync --frozen --no-dev --no-install-project
COPY . .
RUN uv sync --frozen --no-dev --no-editable

FROM builder AS fastp_installer
ARG FASTP_VERSION=0.23.4
RUN wget -O /usr/local/bin/fastp http://opengene.org/fastp/fastp.${FASTP_VERSION}
RUN chmod +x /usr/local/bin/fastp

FROM builder AS htslib_builder
RUN apk add automake autoconf
ARG HTSLIB_VERSION=1.17
RUN wget -O /tmp/htslib.tar.gz https://github.com/samtools/htslib/releases/download/${HTSLIB_VERSION}/htslib-${HTSLIB_VERSION}.tar.bz2
RUN tar -xjC /tmp -f /tmp/htslib.tar.gz
RUN cd /tmp/htslib-${HTSLIB_VERSION} && \
    autoreconf -i && \
    ./configure --prefix=/usr/local/htslib && \
    make && make install

FROM builder AS ivar_builder
RUN apk add automake autoconf
COPY --from=htslib_builder /usr/local/htslib/ /usr/local/htslib/
ARG IVAR_VERSION=1.4.2
# ivar 1.4.2 forgets to include cstdint, which newer GCC versions need
RUN wget -O /tmp/ivar.tar.gz https://github.com/andersen-lab/ivar/archive/refs/tags/v${IVAR_VERSION}.tar.gz
RUN tar -xzC /tmp -f /tmp/ivar.tar.gz
RUN export LD_LIBRARY_PATH=$LD_LIBRARY_PATH:/usr/local/htslib/lib && \
    export LIBRARY_PATH=$LIBRARY_PATH:/usr/local/htslib/lib && \
    export CPATH=$CPATH:/usr/local/htslib/include && \
    cd /tmp/ivar-${IVAR_VERSION} && \
    chmod +x autogen.sh && \
    sh ./autogen.sh && \
    ./configure --prefix=/usr/local/ivar && \
    make CXXFLAGS="-g -O2 -std=c++11 -include cstdint" && make install

FROM python:3.13-alpine
ENV LANG="C.UTF-8" \
    PATH="/opt/codfreq/bin:$PATH" \
    HTSLIB_CONFIGURE_OPTIONS="--enable-plugins" \
    LD_LIBRARY_PATH=/usr/local/lib
RUN apk add --no-cache aws-cli bash gcompat jq libcurl libgcc libstdc++ pigz zip
COPY --from=py_builder /opt/codfreq/ /opt/codfreq/
COPY --from=samtools_builder /usr/local/samtools/ /usr/local/samtools/
COPY --from=minimap2_installer /usr/local/minimap2/ /usr/local/minimap2/
COPY --from=fastp_installer /usr/local/bin/fastp /usr/local/bin/fastp
COPY --from=htslib_builder /usr/local/htslib/lib/libhts.so.3 /usr/lib/
COPY --from=ivar_builder /usr/local/ivar/ /usr/local/ivar/
RUN ln -s ../minimap2/minimap2 /usr/local/bin/minimap2 && \
    ln -s ../samtools/bin/samtools /usr/local/bin/samtools && \
    ln -s ../ivar/bin/ivar /usr/local/bin/ivar
WORKDIR /app
COPY bin/align-all-s3 bin/align-all-local /app/bin/
