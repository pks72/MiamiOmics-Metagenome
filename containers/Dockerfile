# R environment for the MiamiOmics-Metagenome downstream steps
# (BUILD_OBJECTS, ALPHA/BETA_DIVERSITY, DIFFERENTIAL_ABUNDANCE, TAXA_BARPLOT, HUMANN_TABLES).
#
# Build + push (maintainer):
#   docker build -t ghcr.io/pks72/miamiomics-metagenome:0.9.0 containers/
#   docker push ghcr.io/pks72/miamiomics-metagenome:0.9.0
FROM bioconductor/bioconductor_docker:RELEASE_3_22

LABEL org.opencontainers.image.source="https://github.com/pks72/MiamiOmics-Metagenome" \
      org.opencontainers.image.description="R + Bioconductor packages for MiamiOmics-Metagenome downstream analysis" \
      org.opencontainers.image.licenses="MIT"

# Bioconductor 3.22 pins Bioconductor package versions to that release (R 4.5); the same
# release is pinned in environment.yml (bioconda has no 3.21 builds).
# Rfast (an ALDEx2 dependency) and RcppParallel are rebuilt from source: the prebuilt Rfast
# binary links against a different TBB than the installed RcppParallel and fails to load.
RUN Rscript -e 'BiocManager::install(c("phyloseq", "TreeSummarizedExperiment", "ALDEx2"), ask = FALSE, update = FALSE)' \
 && Rscript -e 'install.packages(c("vegan", "permute", "optparse", "ggplot2"), repos = "https://cloud.r-project.org")' \
 && Rscript -e 'install.packages(c("RcppParallel", "Rfast"), repos = "https://cloud.r-project.org", type = "source")' \
 && Rscript -e 'for (p in c("phyloseq","TreeSummarizedExperiment","ALDEx2","vegan","optparse","ggplot2")) library(p, character.only = TRUE)'

# procps provides `ps`, used by Nextflow for task metrics
RUN apt-get update && apt-get install -y --no-install-recommends procps && rm -rf /var/lib/apt/lists/*
