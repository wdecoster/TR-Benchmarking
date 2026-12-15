# TREAT from a release tag, with otter and TRF pinned to the commits that the 2.0.0 benchmark image was built with (2026-12-15: otter development branch 99e49f4, TRF 355c1f9).
# Same recipe as upstream install/docker/Dockerfile of the tag (Debian 11 from archive.debian.org, autoconf/automake for TRF, samtools 1.22.1 from source for CRAM 3.1), except that the
# two clones are pinned, so a rebuild reproduces the image. See docs/ADAPTATIONS.md (A-treat-3).
# Use the official Python image from the Docker Hub
FROM python:3.6.15-slim

# Set the working directory
WORKDIR /app

# Copy the requirements file into the container
COPY requirements.txt .

# Debian 11 (the base of this image) has moved to archive.debian.org: use it for apt
RUN sed -i -e 's|deb.debian.org|archive.debian.org|g' -e 's|security.debian.org|archive.debian.org|g' /etc/apt/sources.list && \
        echo 'Acquire::Check-Valid-Until "false";' > /etc/apt/apt.conf.d/99archive

# Install the dependencies
RUN apt-get update && \
        apt-get install -y --no-install-recommends \
        curl \
        procps \
        ca-certificates \
        bzip2 \
        gcc \
        build-essential \
        autoconf \
        automake \
        libffi-dev \
        libssl-dev \
        git \
        zlib1g-dev \
        libbz2-dev \
        liblzma-dev \
        libcurl4-openssl-dev \
        libncurses5-dev \
        libpng-dev \
        && \
        pip install --no-cache-dir -r requirements.txt && \
        rm -rf /var/lib/apt/lists/*

# Install samtools (with its bundled htslib) from source: the Debian package (1.11) cannot decode CRAM 3.1
ARG SAMTOOLS_VERSION=1.22.1
RUN curl -fsSL https://github.com/samtools/samtools/releases/download/${SAMTOOLS_VERSION}/samtools-${SAMTOOLS_VERSION}.tar.bz2 | tar -xj -C /tmp && \
        cd /tmp/samtools-${SAMTOOLS_VERSION} && \
        ./configure --prefix=/usr/local && \
        make -j4 && make install && \
        cd / && rm -rf /tmp/samtools-${SAMTOOLS_VERSION} && \
        samtools --version

# Install TRF
ARG TRF_COMMIT=355c1f9
RUN git clone https://github.com/Benson-Genomics-Lab/TRF.git /opt/TRF && git -C /opt/TRF checkout ${TRF_COMMIT}
# Set up build directory
WORKDIR /opt/TRF/build
# Configure and build TRF (autoconf/automake: git checkout timestamps make the build regenerate its autotools files)
RUN ../configure && make
# Make it system-wide available
RUN cp src/trf /usr/local/bin/trf

# Install Otter
ARG OTTER_COMMIT=99e49f4
RUN git clone --recursive https://github.com/holstegelab/otter.git /opt/otter2 && git -C /opt/otter2 checkout ${OTTER_COMMIT} && git -C /opt/otter2 submodule update --init --recursive
# Set up build directory
WORKDIR /opt/otter2/include/WFA2-lib
RUN make clean setup lib_wfa
WORKDIR /opt/otter2
RUN mkdir build
RUN make
# Make it system-wide available
RUN cp build/otter /usr/local/bin/otter

# Clone the TREAT GitHub repository (another branch: docker build --build-arg TREAT_BRANCH=<branch> ...)
ARG TREAT_BRANCH=v2.0.0
RUN git clone --branch ${TREAT_BRANCH} https://github.com/holstegelab/TREAT.git /app/treat

# Change working directory to the cloned repository
WORKDIR /app/treat

# Clean image by removing unnecessary programs
RUN apt-get update && apt-get install -y --no-install-recommends \
        build-essential \
        libssl-dev \
        libffi-dev \
        r-base \
        && apt-get autoremove -y \
        && rm -rf /var/lib/apt/lists/*

# Install R packages
RUN Rscript -e "install.packages(c('data.table', 'stringr', 'argparse', 'ggplot2', 'dplyr', 'dendextend', 'berryFunctions'), verbose=F, repos='http://cran.rstudio.com/')"

# Copy the rest of your application files
# COPY . .

# Define the default command to run your application
ENTRYPOINT ["python", "bin/TREAT.py"]
#ENTRYPOINT ["bash"]