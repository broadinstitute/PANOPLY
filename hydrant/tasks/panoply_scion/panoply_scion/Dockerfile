FROM rocker/r-ver:4.6.0
MAINTAINER nclark@broadinstitute.org

# SCION requires R >= 4.0, but panoply_common is built on R 3.6.3, so this image is
# built from rocker/r-ver instead. Once panoply_common is upgraded, this can go back
# to being based on it (it already provides optparse, cmapR, etc.).

# System libraries
#   libxml2, libglpk40: runtime libraries for igraph (a SCION dependency); libgmp10 comes with glpk
RUN apt-get update \
    && apt-get install -y --no-install-recommends libxml2 libglpk40 \
    && rm -rf /var/lib/apt/lists/*


# CRAN packages needed beyond SCION's own dependencies (installed with SCION below):
#   optparse (command-line parsing in the scion_*.R scripts), yaml (reads master-parameters.yaml),
#   remotes (install_github)
RUN install2.r --error --skipinstalled -n $(nproc) optparse yaml remotes

# Install cmapR from prebuilt Linux binaries, using CRAN and BioConductor repositories library
RUN Rscript -e 'options(Ncpus = parallel::detectCores()); \
      install.packages("cmapR", repos = c(getOption("repos"), "https://p3m.dev/bioconductor/__linux__/noble/2026-06-23/packages/3.23/bioc")); \
      stopifnot(requireNamespace("cmapR", quietly = TRUE))' # stop if package didn't build


# SCION and its CRAN dependencies (cluster, doParallel, dtw, dtwclust, fastICA, ggplot2,
# igraph, randomForest, readr). Kept as the last R layer so changing scion_ref only
# rebuilds this step. MAKEFLAGS speeds up the one dependency (Matrix) that gets compiled
# from source here.
ARG scion_ref=master
RUN MAKEFLAGS="-j$(nproc)" Rscript -e "remotes::install_github('nmclark2/SCION', ref = '${scion_ref}', upgrade = 'never')"


## cleanup files from package installs
RUN rm -rf /tmp/downloaded_packages /tmp/Rtmp*


COPY src /prot/proteomics/Projects/PGDAC/src
