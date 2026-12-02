# PTM-SEA notebook image for Terra.
# Terra (Leonardo) only launches custom images that extend one of the Terra base images
# (they define JUPYTER_HOME, the `jupyter` user, the Jupyter startup scripts, ...).
# terra-jupyter-r 3.x ships R >= 4.6 (R >= 4.4.0 is free of the RDS/.Rdata deserialization
# vulnerability CVE-2024-27322), Bioconductor 3.23, pandoc, gsutil, zip and the R kernel.
FROM us.gcr.io/broad-dsp-gcr-public/terra-jupyter-r:3.1.0
USER root

# ssGSEA3 (preprocessGCT, ssGSEA3, plot_ssgsea_heatmap) and the packages used to render the report.
# AnnotationDbi + org.*.eg.db are used by preprocessGCT() to map RefSeq accessions / gene symbols to
# UniProt ids (~1.3 GB together; drop the organisms you don't need).
# (BiocManager::install() only warns when a package fails to install, hence the stopifnot().)
RUN Rscript -e 'options(Ncpus = parallel::detectCores()); \
      pkgs <- c("optparse", "kableExtra", "cmapR", "ComplexHeatmap", "AnnotationDbi", \
                "org.Hs.eg.db", "org.Mm.eg.db", "org.Rn.eg.db", "org.Dr.eg.db"); \
      BiocManager::install(pkgs, ask = FALSE, update = FALSE); \
      stopifnot(sapply(pkgs, requireNamespace, quietly = TRUE))'
RUN Rscript -e 'options(Ncpus = parallel::detectCores()); \
      remotes::install_github("broadinstitute/ssGSEA3.0", repos = BiocManager::repositories(), build_vignettes = FALSE, upgrade = "never"); \
      stopifnot(requireNamespace("ssGSEA3", quietly = TRUE))'
RUN rm -rf /tmp/downloaded_packages /tmp/Rtmp*

RUN mkdir -p /ptm-sea/src /ptm-sea/db/ptmsigdb

# report scripts (setup_PTM-SEA_Notebook.sh copies these from the repo's src/panoply_ssgsea_report into ./src)
ADD src/ssgsea-renderRMD.R /ptm-sea/src/ssgsea-renderRMD.R
ADD src/ssgsea_rmd.rmd /ptm-sea/src/ssgsea_rmd.rmd

# download PTM signature databases (PTMsigDB v2.0.0, human/mouse/rat; flanking sequence and UniProt formats)
RUN for id in flanking uniprot; do \
      for org in human mouse rat; do \
        f=ptm.sig.db.all.${id}.${org}.v2.0.0.gmt; \
        curl -fsSL -o /ptm-sea/db/ptmsigdb/$f https://raw.githubusercontent.com/broadinstitute/ssGSEA3.0/main/db/ptmsigdb/v2.0.0/all/$f || exit 1; \
      done; \
    done

RUN chmod +x /ptm-sea/src/ssgsea-renderRMD.R

ADD terra-functions.R /ptm-sea/src/terra-functions.R

# back to the Terra base image's regular user (entrypoint and working directory are inherited)
USER $USER
