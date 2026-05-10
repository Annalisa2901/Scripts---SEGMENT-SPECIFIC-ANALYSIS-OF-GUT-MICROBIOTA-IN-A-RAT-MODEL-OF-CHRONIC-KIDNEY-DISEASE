#SCRIPT ANÁLISIS DATOS DE SECUENCIACIÓN NANOPORE##
##Creado el 03.12.2025

##1.INSTALACIÓN Y CARGA DE PAQUETES##
#1.1 Definir una funcón para instalar paquetes CRAN si no existen#

install_if_missing <- function(pkg) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(paste("📦 Instalando paquete:", pkg))
    install.packages(pkg)
  } else {
    message(paste("✔ Paquete ya instalado:", pkg))
  }
}

#1.2 Comprobar/instalar devtools (necesario para Github)#

install_if_missing("devtools")

library(devtools)

#1.3 Definir una función para instalar paquetes de Github si no están instalados#

install_github_if_missing <- function(pkg, repo) {
  if (!requireNamespace(pkg, quietly = TRUE)) {
    message(paste("🌐 Instalando", pkg, "desde GitHub:", repo))
    devtools::install_github(repo)
  } else {
    message(paste("✔ Paquete ya instalado:", pkg))
  }
}

#1.4 Instalar paquetes de Github#

install_github_if_missing("phyloseq", "joey711/phyloseq")
install_github_if_missing("qiime2R", "jbisanz/qiime2R")

#1.5 Cargar paquetes de Github#

#install.packages("phyloseq")
#install.packages("qiime2R")

library(phyloseq)


##2. CARGAR METADATOS##

#metadata_file <- "/home/laura/Escritorio/Puesta_punto_Nanopore/Prueba/MetONTIIME/metadata"

##3.CREACIÓN DEL OBJETO PHYLOSEQ##

#physeq <- qza_to_phyloseq(
 # features = "/home/laura/Escritorio/Puesta_punto_Nanopore/Prueba/MetONTIIME/table.qza",
  #taxonomy = "/home/laura/Escritorio/Puesta_punto_Nanopore/Prueba/MetONTIIME/taxonomy.qza",
  #metadata = metadata_file3
)

##5.COMPROBACIÓN DE NOMBRES DE MUESTRAS (SOLO SI HAY UN ERROR)##

physeq_table <- qza_to_phyloseq(
  features = "/home/laura/Escritorio/Puesta_punto_Nanopore/Prueba/MetONTIIME/table.qza"
)
sample_names(physeq_table)


##DESDE AQUì
physeq_table_definitivo <- readRDS("physeq_table_definitivo.rds")
physeq_table = physeq_table_definitivo
##6. FILTRADO##
#Para reducir el número de ASVs (los que no tengan significado biológico y sea ruido)

#install.packages("remotes")
#remotes::install_github("Russel88/MicEco")
#library("MicEco") #Se necesita este paquete para filtrar

#physeq_table <- subset_taxa(physeq_table, Species != "NA NA")
#physeq_table1 <-ps_prune(physeq_table, min.reads=5, min.samples=2) 

physeq_table <-  subset_samples (physeq_table, GROUP != "-") ##comparacion entre grupos, GROUP - quitarlo siempre porque son los controles 
##PONER & GROUP == " "  para filtrar un grupo en concreto (control o kidney disease) Y comparar entre TRAMOS
physeq_table <-  subset_samples (physeq_table, TRACT == "Ascending")
##PONER TRACT == " "  para filtrar un tramo en concreto (Ascending, Descending, Transverse, Rectum) Y comparar entre GRUPOS

#Con lo anterior disminuimos el número de ASVs indicando que el conteo sea como minimo 10 y esté en mínimo 3 muestras
#Para disminuir el FDR. Se reducen los falsos positivos ya que se hacen menos test estadísticos luego. 

## 7. GENERACIÓN DEL OBJETO PHYT_BACT##
phyt_bact <- transform_sample_counts(physeq_table, function(x) x / sum(x)) #phy_bact tiene la abundancia en número de lecturas, phyt_bact en abundancia relativa

## 8. COMPROBACIONES FINALES##

#Con el objeto phyloseq podemos hacer el análisis posterior de parámetros de biodiversidad y estadística
#Debemos comprobar si hay taxones que son 0 en todas las muestras, para evitar futuros errores. Hay que hacerlo con physeq_table y phyt_bact

any(taxa_sums(physeq_table) == 0)
physeq_table <-prune_taxa(taxa_sums(physeq_table)>0, physeq_table)
any(taxa_sums(physeq_table) == 0) 

####ANÁLISIS DE DIVERSIDAD E IDENTIFICACIÓN DE BIOMARCADORES#######

##PARA PONER NOMBRES DE LAS MUESTRAS
##sampledf <- data.frame(sample_data(physeq_table_definitivo))
##sampledf$SampleID <- rownames(sampledf)
##sample_data(physeq_table_definitivo) <- sample_data(sampledf)
##head(sample_data(physeq_table_definitivo))

## 9. ANÁLISIS DE ALFA DIVERSIDAD ##

##--------------------------------------------------------------------------------------------
##UTILIZAR TAMBIEN ESTA PARTE CUANDO SE ANALIZAN LOS DIFERENTES TRAMOS EN UN GRUPO EN CONCRETO
# Para  que el orden en la legenda sea correcto
sample_data(physeq_table)$TRACT <- factor(
  sample_data(physeq_table)$TRACT, 
  levels = c("Ascending", "Transverse", "Descending", "Rectum")
)
##--------------------------------------------------------------------------------------------

#Creas una tabla con la alfa div, en measures indicas los índices que te interesen
alfa_div <- estimate_richness(physeq_table, measures= c("Shannon", "Simpson", "Observed"))
write.table(alfa_div, "alpha.txt", row.names = TRUE, sep = "\t") #Guardar los resultados

#Importante: Cambiar la variable en estudio. En este ejemplo era "GROUP" pero cuando se quiere analizar los tramos de un grupo en concreto hay que poner TRACT
#Cambiar measures para poner los índices de alfa diversidad que quieres que te represente
#Gráfico
#install.packages("ggpubr")
library(ggpubr)

# Comparaciones entre niveles de GROUP o TRACT
comparisons <- combn(
  unique(sample_data(physeq_table)$GROUP),
  2,
  simplify = FALSE
)

# Objeto base
p <- plot_richness(
  physeq_table,
  x = "GROUP", #modificar con TRACT si necesario
  color = "GROUP", #modificar con TRACT si necesario
  measures = c("Observed", "Shannon", "Simpson")
)

# Eliminar SOLO la capa de puntos añadida por plot_richness
p$layers <- p$layers[!sapply(p$layers, function(x)
  inherits(x$geom, "GeomPoint"))]

# Gráfico final
plot_alpha_diversity <- p +
  geom_boxplot(
    aes(fill = GROUP), #modificar con TRACT si necesario
    size = 1,
    alpha = 0.3,
    outlier.shape = NA
  ) +
  stat_compare_means(
    comparisons = comparisons,
    test = "wilcox.test",
    label = "p.signif",
    hide.ns = FALSE,
    textsize = 4,
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  scale_fill_manual(values = c(
    "darkolivegreen3","mediumpurple1","sienna1",
    "thistle2","steelblue1","thistle3"
  )) +
  scale_color_manual(values = c(
    "darkolivegreen","mediumpurple4","sienna3",
    "thistle3","steelblue3","thistle4"
  )) +
  labs(
    title = "Alpha diversity",
    x = NULL,
    y = "Diversity Index"
  ) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1, size = 9),
    axis.text.y = element_text(size = 10),
    legend.position = "bottom",
    legend.title = element_blank(),
    strip.text = element_text(face = "bold")
  )

# Mostrar
print(plot_alpha_diversity)

# Guardar
ggsave(
  filename = "alpha_diversity.pdf",
  plot = plot_alpha_diversity,
  width = 12,
  height = 8,
  dpi = 300,
  units = "in"
)


#Estadística
#Fusionamos la tabla de alfa div con los metadatos para poder hacer la clasificación
sampledf <- data.frame(physeq_table@sam_data)
alfa_div$Sample_ID <- rownames(alfa_div)

# Crear columna Sample_ID a partir de rownames
sampledf$Sample_ID <- rownames(sampledf)
str(sampledf)

sampledf <- sampledf[order(sampledf$Sample_ID),]

#Cambiar el formato de Sample_ID en sampledf
sampledf$Sample_ID <- gsub("-", ".", sampledf$Sample_ID)
#Fusionar los conjuntos de datos ordenados por la columna clave
alfa_div2 <- merge(alfa_div, sampledf, by = "Sample_ID")

#ESTE PARA COMPARACION ENTRE GRUPOS Test de Wilcoxon-Mann-Whitney para muestras independientes no paramétricas (los datos de microbiota suelen serlo)
resultado_prueba <- wilcox.test(Observed~ GROUP, data = alfa_div2)
resultado_prueba

#ESTE PARA COMPARACION ENTRE TRAMOS Test de Kruskal-Wallis, para 4 grupos de muestras independientes no paramétricas (los datos de microbiota suelen serlo)
resultado_prueba <- kruskal.test(Simpson ~ TRACT, data = alfa_div2)
resultado_prueba


## 10. ANÁLISIS DE BETA DIVERSIDAD##

#NMDS
beta_dist_bray <- ordinate(physeq_table, method = "NMDS", distance = "bray")

#Generamos el plot (en method puedes elegir NMDS, pcoa, etc) (en distance puedes elegir bray, z, etc) 
library(ggrepel)
#install.packages("ggdist")
library(ggdist)

##QUITAR label = "SampleID" si no quiero los nombres
#Importante: Cambiar la variable en estudio. En este ejemplo era "GROUP" pero cuando se quiere analizar los tramos de un grupo en concreto hay que poner TRACT

b <- plot_ordination(physeq_table, beta_dist_bray, shape="GROUP", color="GROUP",  label = "SampleID") +
  theme(
    axis.text.x = element_text(size = 8, color = "black"),
    axis.text.y = element_text(size = 8, color = "black"),
    axis.title.x = element_text(size = 10, color = "black"),
    axis.title.y = element_text(size = 10, color = "black"),
    legend.text = element_text(size = 9),
    legend.title = element_text(size = 9),
    legend.position = "right",
    legend.key.size = unit(0.5, "cm"),
    legend.key.width = unit(1, "cm")
  ) +
  geom_point(size = 3.5) +
  scale_color_manual(values = c("darkolivegreen4","mediumpurple4", "sienna3", "pink4")) +
  theme(legend.title = element_blank(),  # Eliminar el título de la leyenda
        plot.title = element_text(hjust = 0.5, size = 12, face = "bold"),  # Añadir título al gráfico
        plot.title.position = "plot"
  ) +
  #Agregar elipses de confianza alrededor de los grupos
  stat_ellipse(aes(group = GROUP, color = GROUP), type = "norm", level = 0.95, geom = "polygon", linetype = 1, fill = NA)

#Añadir el título del gráfico
b <- b + ggtitle("Beta diversity")

#Mostrar el gráfico
print(b)

#Guardar
ggsave("NMDS_plot_highres.png", plot = b, width = 15, height = 7, dpi = 600)

#Hacemos la estadística para la beta diversidad
#Test PERMANOVA para encontar diferencias en la composición entre grupos
#Importante: Cambiar la variable en estudio. En este ejemplo era "GROUP" pero cuando se quiere analizar los tramos de un grupo en concreto hay que poner TRACT

library(vegan)

phy_bactotutable <- as(otu_table(physeq_table), "matrix")
if (taxa_are_rows(physeq_table)) {
  phy_bactotutable <- t(phy_bactotutable)
}
metadf <- data.frame(sample_data(physeq_table))

beta.dist<-vegdist(phy_bactotutable, method='bray')
set.seed(36)
beta.dist<-adonis2(beta.dist~ GROUP, data=metadf)
beta.dist #Para ver la tabla con el p-valor y el valor de R2.


#11.ANÁLISIS LEFSE##
##ANALISIS ENTRE GRUPOS
if (!requireNamespace("remotes", quietly=TRUE))
  install.packages("remotes")
remotes::install_github("yiluheihei/microbiomeMarker")
library(microbiomeMarker) 

set.seed(36)
mm_lefse <- run_lefse(physeq_table,group= "GROUP", taxa_rank="Species", kw_cutoff = 0.01)
mm_lefse
# Acceder a la tabla de marcadores en mm_lefse
marker_table <- mm_lefse@marker_table
marker_table

plot <- plot_ef_bar(mm_lefse) +
  scale_fill_manual(values = c("darkolivegreen4","mediumpurple4", "sienna3", "pink4")) +
  ggtitle("LEfSe")
plot

##ANALISIS ENTRE TRAMOS
library(microbiomeMarker) 

# 1. Orden correcto de los tramos
sample_data(physeq_table)$TRACT <- factor(
  sample_data(physeq_table)$TRACT, 
  levels = c("Ascending", "Transverse", "Descending", "Rectum")
)

# 2. Para que cada tramo tenga un color concreto 
my_colors <- c(
  "Ascending"  = "darkolivegreen4",
  "Transverse" = "mediumpurple4",
  "Descending" = "sienna3",
  "Rectum"     = "pink4"
)

set.seed(36)
# se puede cambiar taxa_rank in "Family", "Genus" o "Species"
mm_lefse <- run_lefse(
  physeq_table, 
  group = "TRACT", 
  taxa_rank = "Species", 
  kw_cutoff = 0.05, 
  lda_cutoff = 2
)

# 3. creacion grafico
plot <- plot_ef_bar(mm_lefse) +
  scale_fill_manual(values = my_colors) + 
  ggtitle("LEfSe") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    legend.title = element_blank()
  )

# Mostrar grafico
print(plot)


#12. GRÁFICO DE BARRAS DE TAXONES MÁS ABUNDANTES ##
#Importante: Cambiar la variable en estudio. En este ejemplo era "GROUP" pero cuando se quiere analizar los tramos de un grupo en concreto hay que poner TRACT

#Cargar librerías
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)

#Agregar al nivel de Género
phy_genus <- tax_glom(physeq_table, taxrank = "Genus")

#Transformar a abundancia relativa por muestra
phy_genus_rel <- transform_sample_counts(phy_genus, function(x) x / sum(x))

#Convertir a data.frame
df <- psmelt(phy_genus_rel)

#Calcular abundancia media por género y seleccionar top 10 global
top10_genus <- df %>%
  group_by(Genus) %>%
  summarise(mean_abundance = mean(Abundance, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_abundance)) %>%
  slice(1:10) %>%
  pull(Genus)

#Filtrar solo top 10 géneros
df_top10 <- df %>%
  filter(Genus %in% top10_genus)

#Calcular abundancia relativa por grupo Age_gender para stacked 100%
df_top10_group <- df_top10 %>%
  group_by(GROUP, Genus) %>%
  summarise(total_abundance = sum(Abundance, na.rm = TRUE), .groups = "drop") %>%
  group_by(GROUP) %>%
  mutate(prop = total_abundance / sum(total_abundance) * 100) %>%
  ungroup()

# Mantener orden de los géneros para colores consistentes
df_top10_group$Genus <- factor(df_top10_group$Genus, levels = top10_genus)

#Gráfico: barras apiladas 100% con colores definidos
ggplot(df_top10_group, aes(x = GROUP, y = prop, fill = Genus)) +
  geom_bar(stat = "identity") +
  scale_fill_manual(values = c(
    "#a6cee3", "#1f78b4", "#b2df8a", "#33a02c", "#fb9a99",
    "#e31a1c", "#fdbf6f", "#ff7f00", "#cab2d6", "#6a3d9a"
  )) +
  labs(
    title = "Top 10 Genus",
    x = NULL,
    y = "Relative Abundance (%)"
  ) +
  scale_y_continuous(expand = c(0,0), limits = c(0,100)) +
  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold"),
    axis.text.x = element_text(angle = 45, hjust = 1),
    legend.position = "bottom"
  )




