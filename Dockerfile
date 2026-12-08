FROM rocker/verse:4.3.0

LABEL maintainer="MR-QSP Team"
LABEL description="QSP Model of IL-6 Pathway Inhibition and Cardiovascular Risk"

# Install system dependencies
RUN apt-get update && \
    apt-get install -y --no-install-recommends \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    libgsl-dev \
    libzmq3-dev \
    && rm -rf /var/lib/apt/lists/*

# Set working directory
WORKDIR /mrqsp

# Copy project files
COPY . /mrqsp/

# Install R packages from requirements
RUN Rscript -e "install.packages('renv')" && \
    Rscript -e "renv::restore()" || \
    Rscript -e "pkgs <- readLines('requirements.txt'); \
    pkgs <- sub('>=.*', '', pkgs); \
    pkgs <- pkgs[nchar(pkgs) > 0]; \
    install.packages(pkgs, dependencies = TRUE)"

# Set up non-root user
RUN useradd -m qspuser && chown -R qspuser:qspuser /mrqsp
USER qspuser

# Default command
CMD ["R"]
