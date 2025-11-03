# Use a base image with Debian or Ubuntu to simplify dependency installation
FROM ubuntu:20.04

# Set environment to non-interactive to avoid prompts
ENV DEBIAN_FRONTEND=noninteractive

# Install dependencies
RUN apt-get update && apt-get install -y \
    build-essential wget zlib1g-dev libncurses5-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev ca-certificates gzip make gcc g++ tar bzip2 \
    perl curl openjdk-8-jre-headless xz-utils git libperlio-gzip-perl \
    autoconf automake libtool pkg-config cpanminus \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Install Samtools 0.1.19
WORKDIR /opt
RUN wget https://sourceforge.net/projects/samtools/files/samtools/0.1.19/samtools-0.1.19.tar.bz2 \
    && tar -xjvf samtools-0.1.19.tar.bz2 && cd samtools-0.1.19 \
    && make \
    && ln -s /opt/samtools-0.1.19/samtools /usr/local/bin/samtools \
    && rm -rf /opt/samtools-0.1.19.tar.bz2

# Install BLAST+ 2.11.0
RUN wget https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.11.0/ncbi-blast-2.11.0+-x64-linux.tar.gz \
    && tar -xzf ncbi-blast-2.11.0+-x64-linux.tar.gz \
    && mv ncbi-blast-2.11.0+ /opt/blastplus \
    && ln -s /opt/blastplus/bin/blastn /usr/local/bin/blastn \
    && rm -rf ncbi-blast-2.11.0+-x64-linux.tar.gz

# Install Perl modules
RUN cpanm install List::MoreUtils \
    && cpanm install List::Util \
    && cpanm install Try::Tiny \
    && cpanm install YAML::Tiny \
    && cpanm install File::Slurp \
    && cpanm install Config::Std \
    && cpanm install Tie::IxHash \
    && cpanm install Test::More \
    && cpanm install CDB_File

# Update PATH environment variable
ENV PATH="/opt/samtools-0.1.19:/opt/blastplus/bin:$PATH"
