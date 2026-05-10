# Eliminamos los paquetes que están causando el conflicto
remove.packages(c("rlang", "vctrs", "ggplot2"))

# Los instalamos de nuevo para asegurar las versiones más recientes
install.packages("rlang")
install.packages("vctrs")
install.packages("ggplot2")

##ANÁLISIS DE RESULTADOS OBTENIDOS MEDIANTE PICRUST2##
#Script generado el 07.05.2025


#Cargar librerias 
library(microbiomeMarker)
library(phyloseq)

#Importar los outputs de Picrust en un objeto phyloseq (formato microbiomeMarker)

#Para leer los metadatos. Importante: Los metadatos se tienen que haber guardado en un archivo de texto
#sam_tab <- "/home/laura/Escritorio/MicroBioScan/Analisis_completo_20012025/picrust2.metadata.tsv"

#Cargamos los datos de las abundancias de las rutas metabólicas obtenidos mediante Picrust2
#feature_tab <- "/home/laura/Escritorio/MicroBioScan/Analisis_completo_20012025_picrust/pathways.out/path_abun_unstrat_descrip.tsv.gz"

#Generamos el objeto phyloseq
#ps <- import_picrust2(feature_tab, sam_tab, trait = "PATHWAY")

#ALTERNATIVA: Cargar el objeto phyloseq previamente generado con los resultados de picrust2 
phyloseq_picrust <- readRDS("phyloseq_picrust.rds")

# Extraemos los nombres de las filas del sample_data
nuevos_nombres <- rownames(sample_data(phyloseq_picrust))

# Se los asignamos a todo el objeto phyloseq
sample_names(phyloseq_picrust) <- nuevos_nombres

##FILTRADO##
#phyloseq_picrust <- subset_taxa(phyloseq_picrust, Species != "NA NA")
#physeq_table1 <-ps_prune(physeq_table, min.reads=5, min.samples=2) 

phyloseq_picrust <-  subset_samples (phyloseq_picrust, GROUP != "-") ##comparacion entre grupos, GROUP - quitarlo siempre porque es el control
phyloseq_picrust <-  subset_samples (phyloseq_picrust, TRACT == "Ascending") ##comparacion entre grupos de un tramo en concreto 
phyloseq_picrust <-  subset_samples (phyloseq_picrust, muestras != "muestra29" & muestras != "muestra30" & muestras != "muestra31" & muestras != "muestra32" & muestras != "muestra33" & muestras != "muestra34") 
##quitar esas muestras porque tienen muy pocas lecturas
phyt_bact <- transform_sample_counts(phyloseq_picrust, function(x) x / sum(x))
ps_picrust = phyloseq_picrust

##QUITAR LAS RUTAS QUE SALE 0 EN TODAS PARA NO TENER PROBLEMAS AL NORMALIZAR
phyloseq_cambiado <- prune_taxa(
  taxa_names(phyloseq_picrust) != "PWY0-1337",
  phyloseq_picrust
)

ps_picrust= phyloseq_cambiado
phyloseq_picrust


#2.NORMALIZAR EL NÚMERO DE LECTURAS
#Comprobamos el número de secuencias que tiene cada muestra
secuencias_inicio= sample_sums(ps_picrust)
secuencias_inicio

#Calculamos el número mínimo de las secuencias y aplicamos la función para que nos normalice las lecturas
total=min(sample_sums(ps_picrust))
total
standf = function(x, t=total) round(t*(x/sum(x)))
standf
physeq_normalizado = transform_sample_counts(ps_picrust, standf)
physeq_normalizado

#Comprobamos que se han normalizado las muestras al número mínimo de lecturas (no salen todas justo en el mínimo, pero es aproximado)
secuencias_normalizadas_min=sample_sums(physeq_normalizado)
secuencias_normalizadas_min

ps_picrust = physeq_normalizado

library(writexl)
library(dplyr)
library(tibble)
library(phyloseq)

# 1. Convertire la otu_table in matrice e poi in data frame
# Usiamo as(..., "matrix") per estrarre correttamente i dati dal formato phyloseq
otu_export <- as.data.frame(as(phyloseq_picrust@otu_table, "matrix")) %>%
  rownames_to_column(var = "ID_Feature") # Qui puoi mettere "OTU" o "KO_Pathway"

# 2. file Excel
write_xlsx(otu_export, "phyloseq_picrust_otu_table.xlsx")


#3.ANÁLISIS DE BETA DIVERSIDAD

#NMDS
beta_dist_bray <- ordinate(ps_picrust, method = "NMDS", distance = "bray")

#Generamos el plot (en method puedes elegir NMDS, pcoa, etc) (en distance puedes elegir bray, z, etc) 
library(phyloseq)
library(ggplot2)
library(ggrepel)
library(ggdist)

##label = "SampleID" para ver nombres muestras
b <- plot_ordination(ps_picrust, beta_dist_bray, shape="GROUP", color="GROUP") +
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

ggsave("NMDS_plot_highres.png", plot = b, width = 15, height = 7, dpi = 600)



#Hacemos la estadística para la beta diversidad
#Test PERMANOVA para encontar diferencias en la composición entre grupos
library(vegan)

phy_bactotutable <- as(otu_table(ps_picrust), "matrix")
if (taxa_are_rows(ps_picrust)) {
  phy_bactotutable <- t(phy_bactotutable)
}
metadf <- data.frame(sample_data(ps_picrust))

beta.dist<-vegdist(phy_bactotutable, method='bray')
set.seed(36)
beta.dist<-adonis2(beta.dist~ GROUP, data=metadf)
beta.dist #Para ver la tabla con el p-valor y el valor de R2.


#4.ANÁLISIS LEFSE
library(microbiomeMarker) 

set.seed(36)
mm_lefse <- run_lefse(ps_picrust,group= "GROUP", taxa_rank = "Picrust_description", kw_cutoff = 0.01)
mm_lefse
# Acceder a la tabla de marcadores en mm_lefse
marker_table <- mm_lefse@marker_table
marker_table

plot <- plot_ef_bar(mm_lefse) +
  scale_fill_manual(values = c("darkolivegreen4","mediumpurple4", "sienna3", "pink4")) +
  ggtitle("LEfSe")
plot


#5.ANÁLISIS DE ALFA DIVERSIDAD
# --- 1. Preparacion de los datos ---
# copia con numero interos porque estimate_richness no funciona con numero con coma
physeq_normalizado = ps_picrust
physeq_counts <- ps_picrust
otu_table(physeq_counts) <- round(otu_table(ps_picrust))

# --- 2. Analisis ---
# calcolos para los index
alfa_div <- estimate_richness(physeq_counts, measures= c("Shannon", "Simpson", "Observed"))

# --- 3. Plot elaborado con ggpubr ---
library(ggpubr)

# comparacion entre grupos
comparisons <- combn(unique(sample_data(physeq_counts)$GROUP), 2, simplify = FALSE)

# plot
p <- plot_richness(physeq_counts, x="GROUP", color="GROUP",
                   measures=c("Observed", "Shannon", "Simpson"))

p$layers <- p$layers[-1]  

plot_alpha_diversity <- p +
  #geom_point(size=2, alpha=0.3, position = position_jitter(width = 0.2)) + 
  geom_boxplot(aes(x=GROUP, color=GROUP, fill=GROUP), size=1, alpha=0.3) +
  stat_compare_means(
    comparisons = comparisons,
    label = "p.signif",
    hide.ns = FALSE,
    test = "wilcox.test",
    textsize = 4,
    symnum.args = list(
      cutpoints = c(0, 0.001, 0.01, 0.05, 1),
      symbols = c("***", "**", "*", "ns")
    )
  ) +
  
  scale_fill_manual(values=c("darkolivegreen3","mediumpurple1", "sienna1", "thistle2","steelblue1", "thistle3")) +
  scale_color_manual(values=c("darkolivegreen","mediumpurple4", "sienna3", "thistle3", "steelblue3", "thistle4")) +
  ggtitle("Alfa diversity") +
  labs(x= NULL, y = NULL) +   
  theme_classic() +
  theme(
    axis.title.x=element_blank(),
    axis.text.x=element_text(angle=45, h=1, size=10, color="black"), 
    axis.text.y=element_text(size=10, color="black"),
    legend.text=element_text(size=10),
    legend.title=element_text(size=10),
    legend.position="bottom",
    plot.title=element_text(hjust=0.5, size=14, face="bold"),
    strip.background = element_blank(), 
    strip.text = element_text(face="bold", size=12)
  )

# visualizar
print(plot_alpha_diversity)

library(dplyr)

#Estadística
#Fusionamos la tabla de alfa div con los metadatos para poder hacer la clasificación
sampledf <- data.frame(ps_picrust@sam_data)
alfa_div$Sample_ID <- rownames(alfa_div)

# Crear columna Sample_ID a partir de rownames
sampledf$Sample_ID <- rownames(sampledf)
str(sampledf)

sampledf <- sampledf[order(sampledf$Sample_ID),]

#Cambiar el formato de Sample_ID en sampledf
sampledf$Sample_ID <- gsub("-", ".", sampledf$Sample_ID)
#Fusionar los conjuntos de datos ordenados por la columna clave
alfa_div2 <- merge(alfa_div, sampledf, by = "Sample_ID")

#Test de Wilcoxon-Mann-Whitney para muestras independientes no paramétricas (los datos de microbiota suelen serlo)
resultado_prueba <- wilcox.test(Observed~ GROUP, data = alfa_div2)
resultado_prueba


#6. GRÁFICO UPSET PLOT
#LIBRERIAS
library(dplyr)
library(ggplot2)
library(ComplexUpset)
library(tibble)
library(UpSetR)
library(ComplexHeatmap) 

# Crear una tabla binaria de presencia/ausencia (1 si la abundancia es mayor que cero)
otu_binaria <- otu_table(ps_picrust)
otu_binaria[otu_binaria > 0] <- 1

# Si las rutas están como filas, transponer
if (taxa_are_rows(ps_picrust)) {
  otu_binaria <- t(otu_binaria)
}

# Añadir la información de los grupos
metadata <- data.frame(sample_data(ps_picrust))

# Agrupar por grupo (por ejemplo, Age_gender)
grupos <- unique(metadata$GROUP)

# Lista para guardar rutas presentes por grupo
rutas_por_grupo <- list()

for (grupo in grupos) {
  muestras_grupo <- rownames(metadata[metadata$GROUP == grupo, ])
  rutas_presencia <- colSums(otu_binaria[muestras_grupo, , drop = FALSE]) > 0
  rutas_por_grupo[[grupo]] <- names(rutas_presencia[rutas_presencia])
}

# Ver cuántas rutas hay en total
total_rutas <- length(colnames(otu_binaria))
cat("Total de rutas:", total_rutas, "\n")

# Convertir a formato binario por grupo
rutas_union <- unique(unlist(rutas_por_grupo))
matriz_rutas <- sapply(grupos, function(g) rutas_union %in% rutas_por_grupo[[g]])
rownames(matriz_rutas) <- rutas_union

# Convertir a tibble para upset
df_upset <- as.data.frame(matriz_rutas + 0)
df_upset <- rownames_to_column(df_upset, "Ruta")

grupo1 <- grupos[1] 
grupo2 <- grupos[2] 

# --- Colonne logiche + gruppo intersezione ---
df_upset <- df_upset %>%
  mutate(
    across(all_of(grupos), ~ . == 1)
  ) %>%
  mutate(
    intersection_group = case_when(
      .data[[grupo1]] & .data[[grupo2]] ~ "shared",
      .data[[grupo1]] ~ grupo1,
      .data[[grupo2]] ~ grupo2,
      TRUE ~ "none"
    )
  )

# --- Palette colores ---
cols <- c(
  "control" = "darkolivegreen3",
  "kidney disease" = "mediumpurple1",
  "shared" = "steelblue1"
)

# --- UpSet plot ---
upset_plot <- ComplexUpset::upset(
  df_upset,
  intersect = grupos,
  width_ratio = 0.1,
  
  # colores barras
  base_annotations = list(
    "Intersection size" = (
      intersection_size(aes(fill = intersection_group), counts = TRUE) +
        scale_fill_manual(values = cols, guide = "none")
    )
  ),
  
  
  set_sizes = (
    upset_set_size() + 
      geom_bar(aes(fill = group), width = 0.6) +
      scale_fill_manual(
        values = c("mediumpurple1", "darkolivegreen3"),
        guide = "none"
      ) + 
      theme(axis.line.x = element_line(color = "black"))
  )
) +
  labs(title = "Shared routes") +
  theme(
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

print(upset_plot)


##LISTA DE LOS PATHWAY DE UN GRUPO EN CONCRETO
library(dplyr)

# 2. verificar que los nombres de los pathways esten en la columna 'Pathway'
if (!"Pathway" %in% colnames(df_upset)) {
  df_upset$Pathway <- rownames(df_upset)
}

# 3. extraer los pathway de un grupo en concreto
pathways_kd_unici <- df_upset %>%
  filter(control == 0 & `kidney disease` == 1) %>% ##poner 1 en el grupo por lo cual quiero la lista de los pathways
  select(Pathway)
tabella_nomi <- as.data.frame(tax_table(ps_picrust))
pathways_finali <- tabella_nomi[pathways_kd_unici$Pathway, "Picrust_description", drop = FALSE]
tutti_gli_id <- taxa_names(ps_picrust)
indici_numerici <- as.numeric(pathways_kd_unici$Pathway)
id_reali_kd <- tutti_gli_id[indici_numerici]
tabella_nomi <- as.data.frame(tax_table(ps_picrust))
pathways_finali <- tabella_nomi[id_reali_kd, "Picrust_description", drop = FALSE]

# 4. visualizar tabla
print(pathways_finali)


##7. GENERAR UN GRÁFICO DE BARRAS CON LAS RUTAS METABÓLICAS MÁS ABUNDANTES
# 1. EXTRAER MATRIZ DE ABUNDANCIAS Y METADATOS
library(phyloseq)
library(dplyr)
library(tidyr)
library(ggplot2)

# Convertir datos de abundancia a data frame
otu_df <- as.data.frame(otu_table(physeq_normalizado))

# Asegurarte de que las filas sean muestras
if (taxa_are_rows(physeq_normalizado)) {
  otu_df <- t(otu_df)
}

# Añadir columna de muestra
otu_df <- as.data.frame(otu_df)
otu_df$SampleID <- rownames(otu_df)

# Obtener metadatos
meta_df <- data.frame(sample_data(physeq_normalizado))
meta_df$SampleID <- rownames(meta_df)

# Combinar datos
otu_meta <- merge(otu_df, meta_df, by = "SampleID")

# 2. AGRUPAR POR CONTINENTE Y CALCULAR MEDIA POR RUTA
# Eliminar columna SampleID y Continent temporalmente
ruta_data <- otu_meta %>%
  select(-SampleID) %>%
  group_by(GROUP) %>%
  summarise(across(where(is.numeric), mean)) %>%
  ungroup()

# Transponer para tener rutas en columnas
ruta_long <- ruta_data %>%
  pivot_longer(-GROUP, names_to = "Ruta", values_to = "Abundancia")

# 3. FILTRAR LAS RUTAS MÁS ABUNDANTES
top_rutas <- ruta_long %>%
  group_by(Ruta) %>%
  summarise(Abundancia_total = sum(Abundancia)) %>%
  arrange(desc(Abundancia_total)) %>%
  slice_head(n = 10) %>%  # Cambia a 15 o 30 si prefieres
  pull(Ruta)

ruta_filtrada <- ruta_long %>%
  filter(Ruta %in% top_rutas)

# 3. FILTRAR LAS RUTAS MÁS ABUNDANTES (eliminando "Reads" si existe)
top_rutas <- ruta_long %>%
  filter(Ruta != "Reads") %>%  # <--- Esto elimina la fila no deseada
  group_by(Ruta) %>%
  summarise(Abundancia_total = sum(Abundancia)) %>%
  arrange(desc(Abundancia_total)) %>%
  slice_head(n = 10) %>%  # Cambia el número según necesidad
  pull(Ruta)

ruta_filtrada <- ruta_long %>%
  filter(Ruta %in% top_rutas)


# 4. GRAFICAR
ggplot(ruta_filtrada, aes(x = GROUP, y = Abundancia, fill = Ruta)) +
  geom_bar(stat = "identity", position = "fill") +
  scale_y_continuous(labels = scales::percent_format()) +
  scale_fill_brewer(palette = "Set3") +  # 👈 aquí
  labs(
    title = "Most abundant metabolic pathways",
    x = "Group",
    y = "Relative abundance",
    fill = "Functional pathway (PICRUSt2)"
  ) +
  theme_minimal(base_size = 12) +
  theme(
    axis.text.x = element_text(angle = 45, hjust = 1),
    plot.title = element_text(hjust = 0.5, face = "bold")
  )

##8. GRAFICO DE BARRAS DE log2 FOLD CHANGE (abundancia diferencial)
##Instalar paquetes
#install.packages("devtools")
#devtools::install_github("cafferychen777/ggpicrust2")
#install.packages("tidyverse")
#if (!requireNamespace("BiocManager", quietly = TRUE))
 # install.packages("BiocManager")

#pkgs <- c("phyloseq", "ALDEx2", "SummarizedExperiment", "Biobase", "devtools",
#          "ComplexHeatmap", "BiocGenerics", "BiocManager", "metagenomeSeq",
 #         "Maaslin2", "edgeR", "lefser", "limma", "KEGGREST", "DESeq2")

#for (pkg in pkgs) {
 # if (!requireNamespace(pkg, quietly = TRUE))
  #  BiocManager::install(pkg)
#}
#install.packages("GGally")


#Cargar librerías
library(readr)
library(ggpicrust2)
library(tibble)
library(tidyverse)
library(ggprism)
library(patchwork)
library(devtools)
library(KEGGREST)
library(GGally)

# If you want to analyze KEGG pathway abundance instead of KO within the pathway, turn ko_to_kegg to TRUE.
# KEGG pathways typically have more explainable descriptions.

# Load metadata as a tibble
# data(metadata)
metadata <- read_delim("C:/Users/righe/Desktop/picrust_nuovo/metadatos_picrust2", delim = "\t", escape_double = FALSE, trim_ws = TRUE)
metadata <- metadata %>% filter(GROUP != "-")
metadata <- metadata %>%
  filter(!muestras %in% c("muestra29", "muestra30", "muestra31", "muestra32", "muestra33", "muestra34"))

# Load KEGG pathway abundance
# data(kegg_abundance)
library(dplyr)

# Load data
ko_data <- read.delim("C:/Users/righe/Desktop/picrust_nuovo/pred_metagenome_unstrat_descrip.tsv")

# Remove description column
ko_data_numeric <- ko_data %>%
  select(-description)

# Run ko2kegg_abundance on cleaned data
kegg_abundance <- ko2kegg_abundance(data=ko_data_numeric)
kegg_abundance <- kegg_abundance %>% select(-contains("control"))
muestras_a_eliminar <- c("muestra29", "muestra30", "muestra31", "muestra32", "muestra33", "muestra34")
kegg_abundance <- kegg_abundance %>%
  select(-any_of(muestras_a_eliminar))

# Perform pathway differential abundance analysis (DAA) using ALDEx2 method
# Please change group to "your_group_column" if you are not using example dataset
daa_results_df <- pathway_daa(abundance = kegg_abundance, metadata = metadata, group = "GROUP", daa_method = "ALDEx2", select = NULL, reference = NULL)

# Filter results for ALDEx2_Welch's t test method
# Please check the unique(daa_results_df$method) and choose one
unique(daa_results_df$method)
daa_sub_method_results_df <- daa_results_df[daa_results_df$method == "ALDEx2_Wilcoxon rank test", ]

# Annotate pathway results using KO to KEGG conversion
daa_annotated_sub_method_results_df <- pathway_annotation(pathway = "KO", daa_results_df = daa_sub_method_results_df, ko_to_kegg = TRUE)

# Generate pathway error bar plot
library(tidyverse)

p <- pathway_errorbar(abundance = kegg_abundance, daa_results_df = daa_annotated_sub_method_results_df, 
                      Group = metadata$GROUP, p_values_threshold = 0.01, order = "pathway_class", ko_to_kegg = TRUE, p_value_bar = TRUE, 
                      colors = c("mediumpurple3", "darkolivegreen3"), x_lab = "pathway_name", max_features = 10, pvalue_size= 3,pathway_class_position = "right",
                      pathway_class_text_size = 3)
p

##CON LA MISMA HERRAMINENTA DE UPSETPLOT
##SE VEEN RUTAS METABOLICAS QUE TIENEN DIFERENCIA ESTADISTICA
# Load metadata as a tibble
# data(metadata)
metadata <- read_delim("C:/Users/righe/Desktop/picrust_nuovo/metadatos_picrust2", delim = "\t", escape_double = FALSE, trim_ws = TRUE)
metadata <- metadata %>% filter(GROUP != "-")
metadata <- metadata %>%
  filter(!muestras %in% c("muestras29", "muestra30", "muestra31", "muestra32", "muestra33", "muestra34"))
# Load data
ko_data <- read.delim("C:/Users/righe/Desktop/picrust_nuovo/path_abun_unstrat_descrip.tsv")
# Remove description column
ko_data_numeric <- ko_data %>%
  select(-description)
kegg_abundance = ko_data_numeric
kegg_abundance <- kegg_abundance %>% select(-contains("control"))
muestras_a_eliminar <- c("muestras29", "muestra30", "muestra31", "muestra32", "muestra33", "muestra34")
kegg_abundance <- kegg_abundance %>%
  select(-any_of(muestras_a_eliminar))

# Perform pathway DAA using LinDA method
# Please change column_to_rownames() to the feature column if you are not using example dataset
# Please change group to "your_group_column" if you are not using example dataset
metacyc_daa_results_df <- pathway_daa(abundance = kegg_abundance %>% column_to_rownames("pathway"), metadata = metadata, group = "GROUP", daa_method = "ALDEx2")
metacyc_daa_results_df <- metacyc_daa_results_df[metacyc_daa_results_df$method == "ALDEx2_Wilcoxon rank test", ]
# Annotate MetaCyc pathway results without KO to KEGG conversion
metacyc_daa_annotated_results_df <- pathway_annotation(pathway = "MetaCyc", daa_results_df = metacyc_daa_results_df, ko_to_kegg = FALSE)

# Generate pathway error bar plot
# Please change column_to_rownames() to the feature column
# Please change Group to metadata$your_group_column if you are not using example dataset
pathway_errorbar(abundance = kegg_abundance %>% column_to_rownames("pathway"), daa_results_df = metacyc_daa_annotated_results_df, 
                 Group = metadata$GROUP, ko_to_kegg = FALSE, p_values_threshold = 0.001, 
                 order = "group", select = NULL, p_value_bar = TRUE, colors = c("mediumpurple3", "darkolivegreen3"), x_lab = "description")

