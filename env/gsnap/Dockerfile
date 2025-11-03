# Use Ubuntu 20.04 as the base image
FROM ubuntu:20.04 AS builder

# Metadata labels
LABEL maintainer="Subrahmanya Nayak"
LABEL version="1.0"
LABEL description="Docker image with GMAP and GSNAP (v2014.12.31), Samtools (v0.1.19), and SeqKit (v2.9.0)."

# Set non-interactive frontend for automated installs
ENV DEBIAN_FRONTEND=noninteractive

# Install essential dependencies
RUN apt-get update && apt-get install -y \
    wget zlib1g-dev libncurses5-dev libbz2-dev liblzma-dev \
    make gcc autoconf automake \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Install GMAP/GSNAP v2014.12.31
WORKDIR /opt
RUN wget http://research-pub.gene.com/gmap/src/gmap-gsnap-2014-12-31.v2.tar.gz && \
    tar -xvzf gmap-gsnap-2014-12-31.v2.tar.gz && \
    cd gmap-2014-12-31 && \
    ./configure --prefix=/opt/gmap && \
    make && make install && \
    rm -rf /opt/gmap-2014-12-31 /opt/gmap-gsnap-2014-12-31.v2.tar.gz

# Install Samtools v0.1.19
RUN wget https://github.com/samtools/samtools/archive/refs/tags/0.1.19.tar.gz && \
    tar -xzvf 0.1.19.tar.gz && \
    cd samtools-0.1.19 && \
    make && \
    cp samtools /usr/local/bin/ && \
    rm -rf /opt/samtools-0.1.19* /opt/0.1.19.tar.gz

# Install SeqKit v2.9.0
RUN wget https://github.com/shenwei356/seqkit/releases/download/v2.9.0/seqkit_linux_amd64.tar.gz && \
    tar -xzvf seqkit_linux_amd64.tar.gz && \
    mv seqkit /usr/local/bin/ && \
    chmod +x /usr/local/bin/seqkit && \
    rm seqkit_linux_amd64.tar.gz

# Final stage to create a minimal runtime image
FROM ubuntu:20.04

# Copy installed tools from the builder stage
COPY --from=builder /opt/gmap /opt/gmap
COPY --from=builder /usr/local/bin/samtools /usr/local/bin/samtools
COPY --from=builder /usr/local/bin/seqkit /usr/local/bin/seqkit

# Update PATH to include GMAP/GSNAP binaries
ENV PATH="/opt/gmap/bin:$PATH"
