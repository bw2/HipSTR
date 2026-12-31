# Build stage. The Rust version is the oldest one that works (rust-version in Cargo.toml).
FROM rust:1.87.0-bookworm AS builder

# cmake builds libdeflate
RUN apt-get update && apt-get install --no-install-recommends -y cmake && rm -rf /var/lib/apt/lists/*
WORKDIR /src
COPY Cargo.toml Cargo.lock ./
COPY src ./src
RUN cargo build --release --locked


FROM debian:bookworm-slim

# samtools and tabix create the indexes that HipSTR needs for its input files. procps and time are for workflow managers.
RUN apt-get update \
    && apt-get install --no-install-recommends -y ca-certificates procps samtools tabix time \
    && rm -rf /var/lib/apt/lists/*

COPY --from=builder /src/target/release/HipSTR /usr/local/bin/HipSTR

# No ENTRYPOINT, so that a command given to the container runs as it is
CMD ["/bin/bash"]
