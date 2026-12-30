FROM rocker/shiny:latest

# Dependencias del sistema para lme4, brglm2, ggplot2, bslib/sass, ragg y systemfonts
RUN apt-get update && apt-get install -y \
    libcurl4-openssl-dev \
    libssl-dev \
    libxml2-dev \
    libfontconfig1-dev \
    libfreetype6-dev \
    libpng-dev \
    libtiff5-dev \
    libjpeg-dev \
    libharfbuzz-dev \
    libfribidi-dev \
    libblas-dev \
    liblapack-dev \
    gfortran \
    cmake \
    pkg-config \
    && rm -rf /var/lib/apt/lists/*

# Instalar dependencias CRAN antes de copiar el paquete (mantiene caché al actualizar código)
RUN R -e "paquetes <- c('lme4', 'brglm2', 'bslib', 'ggplot2', 'jsonlite', 'shiny', 'ragg', 'systemfonts'); instalar <- setdiff(paquetes, rownames(installed.packages())); if (length(instalar)) install.packages(instalar, repos='https://cloud.r-project.org/'); faltan <- setdiff(paquetes, rownames(installed.packages())); if (length(faltan)) stop('Error: No se pudieron instalar: ', paste(faltan, collapse=', '));"

# Copiar e instalar el paquete lsagroups
WORKDIR /root/lsagroups_src
COPY . .
RUN R CMD INSTALL --no-multiarch --with-keep.source .

EXPOSE 3838
CMD ["R", "-e", "shiny::runApp(system.file('app', package = 'lsagroups'), host = '0.0.0.0', port = 3838)"]
