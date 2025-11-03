# Use Ubuntu 20.04 as the base image
FROM ubuntu:20.04

# Set environment variable to avoid interactive prompts during package installation
ENV DEBIAN_FRONTEND=noninteractive

# Update and install necessary packages
RUN apt-get update && apt-get install -y \
    build-essential procps perl cpanminus \
    wget zlib1g-dev libncurses5-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev ca-certificates gzip make gcc g++ tar bzip2 \
    curl xz-utils git libperlio-gzip-perl \
    autoconf automake libtool pkg-config \
    && apt-get clean \
    && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Install samtools (version 0.1.19)
RUN wget https://github.com/samtools/samtools/archive/refs/tags/0.1.19.tar.gz && \
    tar -xzvf 0.1.19.tar.gz && \
    cd samtools-0.1.19 && \
    make && \
    cp samtools /usr/local/bin/ && \
    rm -rf /samtools-0.1.19 0.1.19.tar.gz

# Install required Perl modules using cpanminus
RUN cpanm install List::MoreUtils \
    List::Util \
    Try::Tiny \
    YAML::Tiny \
    File::Slurp \
    Config::Std \
    Tie::IxHash \
    Test::More \
    CDB_File \
    BSD::Resource \
    File::Temp \
    File::Copy \
    File::Path \
    Cwd \
    Getopt::Std \
    && rm -rf ~/.cpanm

# Add custom scripts directory and set it in PATH
RUN mkdir -p /usr/local/scripts
ENV PATH="/usr/local/scripts:$PATH"
ENV PERL5LIB="/usr/local/scripts"

# Copy Perl modules and scripts to the container
COPY meta_data.pm /usr/local/scripts/
COPY projects.pm /usr/local/scripts/
COPY qc_warn_util.pm /usr/local/scripts/

# Ensure all scripts have executable permissions
RUN chmod -R 755 /usr/local/scripts
