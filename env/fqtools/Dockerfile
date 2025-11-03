FROM ubuntu:20.04

ENV DEBIAN_FRONTEND=noninteractive

# Install dependencies
RUN apt-get update && apt-get install -y \
    build-essential wget zlib1g-dev libncurses5-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev ca-certificates gzip make gcc g++ tar bzip2 \
    perl curl openjdk-8-jre-headless xz-utils git libperlio-gzip-perl \
    autoconf automake libtool pkg-config libgtextutils-dev \
    perl cpanminus pkg-config gettext libpcre3-dev procps \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Install htslib (v1.6) from source
RUN wget https://github.com/samtools/htslib/archive/refs/tags/1.6.tar.gz \
    && tar -xzf 1.6.tar.gz && mv htslib-1.6 htslib_1.6 \
    && cd htslib_1.6 \
    && autoheader && autoconf \
    && ./configure \
    && make && make install \
    && rm -rf 1.6.tar.gz

# Install fqtools version 2.0
RUN wget https://github.com/alastair-droop/fqtools/archive/refs/tags/986e451.tar.gz \
    && tar -xzf 986e451.tar.gz && mv fqtools-986e451 fqtools_2.0 \
    && cd fqtools_2.0 && make \
    && rm -rf 986e451.tar.gz

# Install FASTX Toolkit v0.0.14
RUN wget https://github.com/agordon/fastx_toolkit/releases/download/0.0.14/fastx_toolkit-0.0.14.tar.bz2 && \
    tar -xjvf fastx_toolkit-0.0.14.tar.bz2 && \
    cd fastx_toolkit-0.0.14 && \
    ./configure && make CXXFLAGS="-Wno-error=implicit-fallthrough" && make install && \
    rm -rf fastx_toolkit-0.0.14*

# Install fastqtools version 0.8
RUN wget https://github.com/dcjones/fastq-tools/archive/refs/tags/v0.8.tar.gz \
    && tar -xzf v0.8.tar.gz \
    && cd fastq-tools-0.8 \
    && autoreconf -i && ./configure && make && make install \
    && rm -rf v0.8.tar.gz fastq-tools-0.8

# Install USEARCH version 8.1.1861
RUN wget --no-check-certificate https://drive5.com/downloads/usearch8.1.1861_i86linux32.gz \
    && gunzip usearch8.1.1861_i86linux32.gz \
    && mv usearch8.1.1861_i86linux32 /usr/local/bin/usearch \
    && chmod +x /usr/local/bin/usearch

# Set environment variables for the newly added tools
ENV LD_LIBRARY_PATH="htslib_1.6"
ENV PATH="fqtools_2.0/bin:fastx_toolkit-0.0.14/bin:run_fqtools.pl:/usr/local/bin:$PATH"
ENV fq_tools_bin="fqtools_2.0/bin/fqtools"
ENV fastx_qual_bin="fastx_toolkit-0.0.14/bin/fastx_quality_stats"
ENV fq_kmers_bin="fqtools_2.0/bin/fastq-kmers"
ENV usearch_bin="/usr/local/bin/usearch"

# Install required Perl modules
RUN cpanm install List::MoreUtils \
    && cpanm install List::Util \
    && cpanm install Try::Tiny \
    && cpanm install YAML::Tiny \
    && cpanm install File::Slurp \
    && cpanm install Config::Std \
    && cpanm install Tie::IxHash \
    && cpanm install Test::More \
    && cpanm install CDB_File

# Create a directory for Perl scripts and add it to PATH
RUN mkdir -p /usr/local/scripts
ENV PATH="/usr/local/scripts:$PATH"

# Copy Perl scripts and modules to the container
COPY transport.pm /usr/local/scripts/
ENV PERL5LIB="/usr/local/scripts"
