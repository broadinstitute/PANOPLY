FROM us.gcr.io/broad-dsp-gcr-public/terra-jupyter-r:2.1.9
USER root

RUN apt-get update && apt-get install -y dos2unix nano

# ssGSEA3 (preprocessGCT, ssGSEA3, plot_ssgsea_heatmap) and the packages used to render the report.
# Annotation packages are needed by preprocessGCT() to map RefSeq/gene symbols to UniProt accessions.
RUN R -e 'install.packages(c("remotes", "optparse", "yaml", "glue", "kableExtra"))'
RUN R -e 'BiocManager::install(c("rhdf5", "cmapR", "ComplexHeatmap", "AnnotationDbi", "org.Hs.eg.db", "org.Mm.eg.db", "org.Rn.eg.db", "org.Dr.eg.db"), ask = FALSE, update = FALSE)'
RUN R -e 'remotes::install_github("broadinstitute/ssGSEA3.0", repos = BiocManager::repositories(), upgrade = "never"); stopifnot(requireNamespace("ssGSEA3", quietly = TRUE))'

RUN mkdir -p /ptm-sea/src
RUN mkdir -p /ptm-sea/db/ptmsigdb

# report scripts (setup_PTM-SEA_Notebook.sh copies these from the repo's src/panoply_ssgsea_report into ./src)
ADD src/ssgsea-renderRMD.R /ptm-sea/src/ssgsea-renderRMD.R
ADD src/ssgsea_rmd.rmd /ptm-sea/src/ssgsea_rmd.rmd
RUN dos2unix /ptm-sea/src/*

# download PTM signature databases (PTMsigDB v2.0.0, human/mouse/rat; flanking sequence and UniProt formats)
RUN for id in flanking uniprot; do \
      for org in human mouse rat; do \
        f=ptm.sig.db.all.${id}.${org}.v2.0.0.gmt; \
        wget -q -O /ptm-sea/db/ptmsigdb/$f https://raw.githubusercontent.com/broadinstitute/ssGSEA3.0/main/db/ptmsigdb/v2.0.0/all/$f || exit 1; \
      done; \
    done

RUN chmod +x /ptm-sea/src/ssgsea-renderRMD.R

ADD terra-functions.R /ptm-sea/src/terra-functions.R

USER $USER
