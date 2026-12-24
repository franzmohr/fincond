# Image that reproduces the Ubuntu leg of .github/workflows/R-CMD-check.yaml
# locally, so the checks can be run before anything is pushed to GitHub.
#
# The build context only needs to contain this file and the package
# DESCRIPTION; tools/check-docker.sh assembles such a context.
ARG R_VERSION=latest
FROM rocker/r-ver:${R_VERSION}

# pandoc builds the vignettes, ghostscript and qpdf are what
# --compact-vignettes=gs+qpdf calls, the -dev packages are needed by the
# packages that fetch and check sources (remotes, covr, xml2).
RUN apt-get update \
    && apt-get install -y --no-install-recommends \
        ghostscript \
        git \
        libcurl4-openssl-dev \
        libssl-dev \
        libxml2-dev \
        pandoc \
        qpdf \
    && rm -rf /var/lib/apt/lists/*

RUN install2.r --error --skipinstalled remotes rcmdcheck covr xml2

# Mirrors r-lib/actions/setup-r-dependencies: the dependencies come from the
# DESCRIPTION, including the GitHub package named in Remotes. Copying the
# DESCRIPTION in means the layer is rebuilt whenever a dependency changes.
COPY DESCRIPTION /tmp/pkg/DESCRIPTION
RUN Rscript -e 'remotes::install_deps("/tmp/pkg", dependencies = TRUE, upgrade = "never")'
