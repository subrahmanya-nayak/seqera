FROM ubuntu:20.04

ENV DEBIAN_FRONTEND=noninteractive

# Update the package repository and install necessary packages
RUN apt-get update && apt-get install -y \
    build-essential \
    procps \
    perl \
    cpanminus \
    && rm -rf /var/lib/apt/lists/*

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
