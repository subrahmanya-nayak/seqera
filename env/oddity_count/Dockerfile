# Use Ubuntu 20.04 as the base image
FROM ubuntu:20.04

# Set environment variables
ENV DEBIAN_FRONTEND=noninteractive

# Install minimal required system dependencies
RUN apt-get update && apt-get install -y \
    build-essential wget curl make gcc g++ zlib1g-dev libbz2-dev liblzma-dev \
    libncurses5-dev libcurl4-openssl-dev ca-certificates gzip bzip2 tar xz-utils \
    perl cpanminus libperlio-gzip-perl procps coreutils \
    && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Set working directory for building tools
WORKDIR /build

# Install cdbmake (version 0.75)
RUN wget http://cr.yp.to/cdb/cdb-0.75.tar.gz && \
    gunzip cdb-0.75.tar.gz && \
    tar -xf cdb-0.75.tar && \
    cd cdb-0.75 && \
    echo "gcc -O2 -fcommon -include /usr/include/errno.h" > conf-cc && \
    echo "gcc -s" > conf-ld && \
    make && \
    make setup check && \
    rm -rf /build/cdb-0.75*

# Install tabix and bgzip (version 0.2.6)
RUN wget https://sourceforge.net/projects/samtools/files/tabix/tabix-0.2.6.tar.bz2 && \
    tar -xjf tabix-0.2.6.tar.bz2 && \
    cd tabix-0.2.6 && \
    make && \
    cp tabix bgzip /usr/local/bin/ && \
    rm -rf /build/tabix-0.2.6*

# Install samtools (version 0.1.19)
RUN wget https://github.com/samtools/samtools/archive/refs/tags/0.1.19.tar.gz && \
    tar -xzvf 0.1.19.tar.gz && \
    cd samtools-0.1.19 && \
    make && \
    cp samtools /usr/local/bin/ && \
    rm -rf /build/samtools-0.1.19*

# Install required Perl modules
RUN cpanm List::MoreUtils \
    List::Util \
    Try::Tiny \
    YAML::Tiny \
    File::Slurp \
    Config::Std \
    Tie::IxHash \
    Test::More \
    CDB_File \
    File::Temp \
    File::Copy \
    File::Path \
    Cwd \
    Getopt::Std

# Clean up after cpanm
RUN rm -rf ~/.cpanm

# Add binaries to PATH
ENV PATH="/usr/local/bin:${PATH}"

# Create a directory for Perl scripts and add it to PATH
RUN mkdir -p /usr/local/scripts
ENV PATH="/usr/local/scripts:$PATH"

# Copy Perl scripts and modules to the container
COPY transport.pm /usr/local/scripts/
COPY counting_utils.pm /usr/local/scripts/
ENV PERL5LIB="/usr/local/scripts"