FROM ubuntu:20.04

ENV DEBIAN_FRONTEND=noninteractive

# Update the package repository and install necessary packages
RUN apt-get update && apt-get install -y \
    build-essential \
    procps \
    perl \
    cpanminus \
    openjdk-11-jdk-headless \
    && rm -rf /var/lib/apt/lists/*

# Set JAVA_HOME environment variable
ENV JAVA_HOME=/usr/lib/jvm/java-11-openjdk-amd64
ENV PATH="$JAVA_HOME/bin:$PATH"

# Install required Perl modules
RUN cpanm install List::MoreUtils \
    && cpanm install List::Util \
    && cpanm install Try::Tiny \
    && cpanm install YAML::Tiny \
    && cpanm install File::Slurp \
    && cpanm install Config::Std \
    && cpanm install Tie::IxHash \
    && cpanm install Test::More \
    && cpanm install CDB_File \
    && cpanm install BSD::Resource

# Create a directory for Perl scripts and add it to PATH
RUN mkdir -p /usr/local/scripts
ENV PATH="/usr/local/scripts:$PATH"

# Copy Perl scripts and modules to the container
COPY generateBaseQualityQCMetrics.pl /usr/local/scripts/
COPY meta_data.pm /usr/local/scripts/
COPY projects.pm /usr/local/scripts/
COPY qc_warn_util.pm /usr/local/scripts/
ENV PERL5LIB="/usr/local/scripts"

# Copy Java classes or JAR file to the container
COPY BaseQualityQCCalculator.class /usr/local/classes/
COPY MultiparametricFunction.class /usr/local/classes/
COPY BeesOptimizer.class /usr/local/classes/
COPY CombinedFastxReader.class /usr/local/classes/
COPY NormalizedBaseQualityModel.class /usr/local/classes/
COPY TwoParameterLogisticModel.class /usr/local/classes/

# Ensure all scripts have executable permissions
RUN chmod -R 755 /usr/local/scripts
