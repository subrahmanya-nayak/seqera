# Use Ubuntu 20.04 as the base image
FROM ubuntu:20.04

# Set non-interactive environment to avoid prompts
ENV DEBIAN_FRONTEND=noninteractive

# Install necessary dependencies
RUN apt-get update && apt-get install -y \
    build-essential wget zlib1g-dev libncurses5-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev ca-certificates gzip make gcc g++ tar bzip2 \
    perl curl openjdk-8-jre-headless xz-utils git libperlio-gzip-perl \
    autoconf automake libtool procps pkg-config cpanminus \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Install Samtools 0.1.19
WORKDIR /opt
RUN wget https://sourceforge.net/projects/samtools/files/samtools/0.1.19/samtools-0.1.19.tar.bz2 \
    && tar -xjvf samtools-0.1.19.tar.bz2 && cd samtools-0.1.19 \
    && make \
    && cp samtools /usr/local/bin/ \
    && rm -rf /opt/samtools-0.1.19.tar.bz2

# Install Tabix 0.2.6
RUN wget https://sourceforge.net/projects/samtools/files/tabix/tabix-0.2.6.tar.bz2 \
    && tar -xjvf tabix-0.2.6.tar.bz2 && cd tabix-0.2.6 \
    && make \
    && cp tabix /usr/local/bin/ \
    && rm -rf /opt/tabix-0.2.6.tar.bz2

# Install Bedtools 2.30.0
RUN wget https://github.com/arq5x/bedtools2/releases/download/v2.30.0/bedtools.static.binary \
    && chmod +x bedtools.static.binary \
    && mv bedtools.static.binary /usr/local/bin/bedtools

# Install Perl modules
RUN cpanm --notest List::MoreUtils List::Util Try::Tiny YAML::Tiny File::Slurp \
    Config::Std Tie::IxHash Test::More CDB_File File::Temp Carp JSON

# Ensure PATH is updated
ENV PATH="/usr/local/bin:$PATH"
