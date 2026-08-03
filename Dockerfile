# ── Build stage ───────────────────────────────────────────────────────────────
# bookworm = glibc 2.36 (matches the runtime image below). clang+cmake are needed
# to build the bundled htslib (clang/bindgen) and HDF5 (cmake) from source.
FROM rust:1-bookworm AS builder

# clang/bindgen build the bundled htslib; a recent CMake (>=3.26, newer than the
# apt one) builds the bundled HDF5 from source.
RUN apt-get update && apt-get install -y \
    clang libclang-dev curl \
    libbz2-dev liblzma-dev zlib1g-dev \
    && rm -rf /var/lib/apt/lists/*
RUN CMV=3.30.5 \
    && curl -fsSL "https://github.com/Kitware/CMake/releases/download/v${CMV}/cmake-${CMV}-linux-x86_64.tar.gz" \
       | tar xz -C /opt
ENV PATH="/opt/cmake-3.30.5-linux-x86_64/bin:${PATH}"

WORKDIR /build
COPY Cargo.toml Cargo.lock ./
COPY src/ src/

RUN cargo build --release --locked

# ── Runtime stage ─────────────────────────────────────────────────────────────
FROM debian:bookworm-slim

# cnunify links rust-htslib statically and never shells out to samtools, so the
# runtime image only needs the compression libs (production audit MEDIUM #9).
RUN apt-get update && apt-get install -y \
    libbz2-1.0 liblzma5 zlib1g \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /build/target/release/cnunify /usr/local/bin/cnunify

ENTRYPOINT ["cnunify"]
CMD ["--help"]
