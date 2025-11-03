# Use an official Perl image as a base
FROM perl:5.38-slim

# Update the package repository and install dependencies, including procps for 'ps'
RUN apt-get update && apt-get install -y \
    build-essential \
    cpanminus \
    procps \
    && rm -rf /var/lib/apt/lists/*

# Install the required Perl modules using cpanm
RUN cpanm install List::MoreUtils

# Install any other Perl modules you need (add them here)
RUN cpanm install List::Util \
    && cpanm install Try::Tiny \
    && cpanm install YAML::Tiny \
    && cpanm install File::Slurp