# hash:sha256:9c49f5703885ca4b37028f3444328915e1feb4997bdd9e896f7d174ec5b9d1d5
FROM registry.acmecorp-cfn-demo.codeocean.com/codeocean/py-r:python3.10.12-R4.2.2-IRkernel-ubuntu22.04

ARG DEBIAN_FRONTEND=noninteractive

ARG GIT_ASKPASS
ARG GIT_ACCESS_TOKEN
COPY git-askpass /

RUN mamba install -y \
        r-base==4.2.2 \
    && mamba clean -ya

RUN Rscript -e 'remotes::install_version("BiocManager", "1.30.21.1")' \
    && Rscript -e 'remotes::install_version("svglite", "2.1.1")'

RUN Rscript -e 'options(warn=2); install.packages("BiocManager")'
RUN Rscript -e 'options(warn=2); BiocManager::install(c( \
        "BiocGenerics", \
        "BiocVersion", \
        "DESeq2", \
        "tximport" \
    ))' # Original versions: 0.44.0 3.16.0 1.38.3 1.26.1
