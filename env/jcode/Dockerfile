# Base image
FROM ubuntu:20.04 AS builder

LABEL maintainer="Ankush"
LABEL version="1.0"
LABEL description="Docker image with Perl (v5.30), python (v3.8), Java (v8) and AWS CLI (v2.18.1)."

# Set environment variables
ENV DEBIAN_FRONTEND=noninteractive
ENV BBMAP_MEMORY="8g"

# Install system dependencies
RUN apt-get update && apt-get install -y \
    build-essential wget zlib1g-dev libncurses5-dev libbz2-dev liblzma-dev \
    libcurl4-openssl-dev ca-certificates gzip make gcc g++ tar bzip2 \
    perl curl openjdk-8-jre-headless xz-utils git libperlio-gzip-perl \
    autoconf automake libtool pkg-config libgtextutils-dev \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

RUN apt-get update && apt-get install -y software-properties-common gcc && \
    add-apt-repository -y ppa:deadsnakes/ppa

RUN apt-get update && apt-get install -y python3.8 python3-distutils python3-pip python3-apt

# Pull AWS CLI v2 from Amazon's official image and copy it to the final image
FROM amazon/aws-cli:2.18.1 AS awscli

# Final stage to minimize image size
FROM ubuntu:20.04 AS final

# Set memory limit for BBMap
ENV BBMAP_MEMORY="8g"

# Copy tools from the builder stage
COPY --from=builder /usr/local/bin/ /usr/local/bin/

# Copy AWS CLI from the AWS CLI image
COPY --from=awscli /usr/local/aws-cli/ /usr/local/aws-cli/
COPY --from=awscli /usr/local/bin/aws /usr/local/bin/aws

# Install runtime dependencies
RUN apt-get update && apt-get install -y \
    openjdk-8-jre-headless \
    && apt-get clean && rm -rf /var/lib/apt/lists/* /tmp/* /var/tmp/*

# Set paths for installed tools
ENV PATH="/opt/gmap/bin:/opt/bbmap:/usr/local/aws-cli/v2/current/bin:$PATH"

WORKDIR /data

CMD ["bash"]
<<<<<<< HEAD


=======
>>>>>>> origin/dev
