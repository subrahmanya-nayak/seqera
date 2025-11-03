# Use a base image with Debian or Ubuntu to simplify dependency installation
FROM ubuntu:20.04

# Set environment to non-interactive to avoid prompts
ENV DEBIAN_FRONTEND=noninteractive

# Install dependencies including ICU and PCRE2 libraries
RUN apt-get update && apt-get install -y \
    build-essential wget zlib1g-dev libncurses5-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev ca-certificates gzip make gcc g++ tar bzip2 \
    perl curl openjdk-8-jre-headless xz-utils git libperlio-gzip-perl \
    autoconf automake libtool pkg-config cpanminus \
    gfortran \
    libreadline-dev \
    libx11-dev \
    libxt-dev \
    libjpeg-dev \
    libtiff-dev \
    libpng-dev \
    libicu-dev \
    libpcre2-dev \
    libxml2-dev \
    libssl-dev \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Install Samtools 0.1.19
WORKDIR /opt
RUN wget https://sourceforge.net/projects/samtools/files/samtools/0.1.19/samtools-0.1.19.tar.bz2 \
    && tar -xjvf samtools-0.1.19.tar.bz2 && cd samtools-0.1.19 \
    && make \
    && ln -s /opt/samtools-0.1.19/samtools /usr/local/bin/samtools \
    && rm -rf /opt/samtools-0.1.19.tar.bz2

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

# Install R
RUN wget https://cran.r-project.org/src/base/R-4/R-4.1.2.tar.gz \
    && tar -xzf R-4.1.2.tar.gz \
    && cd R-4.1.2 \
    && ./configure --prefix=/usr/local/R/4.1.2 \
    && make \
    && make install \
    && rm -rf /R-4.1.2.tar.gz

# Update PATH to include the installed R location
ENV R_BIN="/usr/local/R/4.1.2/bin"
ENV PATH="${R_BIN}:$PATH"

# Update PATH environment variable for Samtools installation
ENV PATH="/opt/samtools-0.1.19:$PATH"

# Install missing dependencies for Hmisc
RUN Rscript -e "install.packages(c('ggplot2', 'latticeExtra', 'gtable', 'gridExtra', 'data.table', 'htmlTable', 'viridis', 'htmltools', 'base64enc', 'lars', 'Formula'), repos='http://cran.r-project.org')"

# Install the specific version of Hmisc
RUN Rscript -e "install.packages('https://cran.r-project.org/src/contrib/Archive/Hmisc/Hmisc_4.7-1.tar.gz', repos = NULL, type = 'source')"

# Verify the R installation
RUN R --version

# Install CDB
RUN wget https://cr.yp.to/cdb/cdb-0.75.tar.gz \
    && tar -xvzf cdb-0.75.tar.gz && cd cdb-0.75 \
    && echo 'gcc -O2 -fcommon -include /usr/include/errno.h' > conf-cc \
    && echo 'gcc -s' > conf-ld \
    && make \
    && make setup check
