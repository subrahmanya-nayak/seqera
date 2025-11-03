# Use Ubuntu 20.04 as the base image
FROM ubuntu:20.04

# Set non-interactive mode to avoid prompts during installation
ENV DEBIAN_FRONTEND=noninteractive

# Install required system packages and libraries
RUN apt-get update && apt-get install -y \
    build-essential wget make gcc g++ \
    gzip bzip2 zlib1g-dev \
    perl libperlio-gzip-perl cpanminus \
    procps pkg-config coreutils \
    libbz2-dev liblzma-dev \
    autoconf automake libtool libncurses5-dev \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Install Samtools v0.1.19
RUN wget https://github.com/samtools/samtools/archive/refs/tags/0.1.19.tar.gz && \
    tar -xzvf 0.1.19.tar.gz && \
    cd samtools-0.1.19 && \
    make && \
    cp samtools /usr/local/bin/ && \
    rm -rf samtools-0.1.19* 0.1.19.tar.gz

# Install required Perl modules
RUN cpanm install List::MoreUtils \
    List::Util \
    Try::Tiny \
    YAML::Tiny \
    File::Slurp \
    Config::Std \
    Tie::IxHash \
    CDB_File \
    BSD::Resource \
    File::Path \
    IO::Compress::Gzip \
    JSON

# Create a directory for Perl scripts and add it to PATH
RUN mkdir -p /usr/local/scripts
ENV PATH="/usr/local/scripts:$PATH"

# Copy Perl scripts and modules to the container
COPY transport.pm /usr/local/scripts/
ENV PERL5LIB="/usr/local/scripts"
