FROM mambaorg/micromamba:1.5.10

LABEL description="arglobe_finder: find antibiotic resistance genes with the rules of the ARGlobe catalog and place them among the ARGlobe global ARGs"

# External tools (DIAMOND 2.1.17, MMseqs2 18.8cc5c, Prodigal 2.6.3, GNU parallel, gawk,
# Python + pandas) from an exact conda lock of the environment that built the reference
# database, so results match it. The image does not contain the database (available from the
# authors on request): unpack it with
# `arglobe_finder download-db` into a mounted directory (see README).
COPY --chown=$MAMBA_USER:$MAMBA_USER conda-linux-64.lock /tmp/env.lock
RUN micromamba install -y -n base -f /tmp/env.lock && rm /tmp/env.lock
# --tree only: MAFFT, FastTree, EPA-ng, gappa (not in the lock)
RUN micromamba install -y -n base -c conda-forge -c bioconda mafft fasttree epa-ng gappa && micromamba clean -a -y

# curl for download-db
USER root
RUN apt-get update \
    && apt-get install -y --no-install-recommends curl ca-certificates \
    && rm -rf /var/lib/apt/lists/*

COPY bin/ /opt/arglobe_finder/bin/
COPY libexec/ /opt/arglobe_finder/libexec/
COPY examples/ /opt/arglobe_finder/examples/
# the ARGFAM database for --tree (~70 MB), used by default
COPY argfam_db/ /opt/arglobe_finder/argfam_db/
RUN chmod -R a+rX /opt/arglobe_finder \
    && chmod a+x /opt/arglobe_finder/bin/arglobe_finder /opt/arglobe_finder/examples/run_examples.sh

# ARGLOBE_DB=/db: a database mounted at /db is used without -d
ENV PATH=/opt/conda/bin:/opt/arglobe_finder/bin:$PATH \
    ARGLOBE_DB=/db \
    HOME=/tmp
WORKDIR /data
USER $MAMBA_USER

# micromamba's entrypoint activates the environment, then runs arglobe_finder
ENTRYPOINT ["/usr/local/bin/_entrypoint.sh", "arglobe_finder"]
CMD ["--help"]
