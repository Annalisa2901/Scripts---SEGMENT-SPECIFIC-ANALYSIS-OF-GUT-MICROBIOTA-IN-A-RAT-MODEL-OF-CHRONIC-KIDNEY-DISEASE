
##SCRIPT CORRELACIÓN BIOMARCADORES LEFSE Y METABOLITOS##


## 0. Librerías
library(phyloseq)
library(microbiomeMarker)
library(Hmisc)
library(pheatmap)
library(dplyr)
library(tidyr)
library(tibble)
library(ggplot2)
set.seed(123)

#physeq_table = readRDS("physeq_table_definitivo")
physeq_table = physeq_table_definitivo

physeq_table <-  subset_samples (physeq_table, GROUP !="-") 
##comparacion entre grupos, GROUP - quitarlo siempre porque son los controles

physeq_table = subset_samples (physeq_table, TRACT == "Descending")
##PONER TRACT == " "  para filtrar un tramo en concreto (Ascending, Descending, Transverse, Rectum) Y comparar entre GRUPOS

#   FILTRADO
physeq_table <- subset_taxa(physeq_table, Species != "NA NA")
physeq_table <- filter_taxa(physeq_table, function(x) sum(x >= 5) >= 2, TRUE)
physeq_table <- subset_samples(physeq_table, GROUP != "-" & TRACT == "Descending")

# quitar taxa con abundancia 0
physeq_table <- prune_taxa(taxa_sums(physeq_table) > 0, physeq_table)

##LEfSe
set.seed(36) 

mm_lefse <- run_lefse(
  physeq_table,           
  group = "GROUP",
  taxa_rank = "Genus",   
  kw_cutoff = 0.01
)

# Plot
plot <- plot_ef_bar(mm_lefse) +
  scale_fill_manual(values = c("darkolivegreen4","mediumpurple4", "sienna3", "pink4")) +
  ggtitle("Genus")
print(plot)

## Crear el objeto de géneros filtrados ---
# Esto colapsa la tabla filtrada a nivel de género para que el resto del script funcione
physeq_genus <- tax_glom(physeq_table, taxrank = "Genus")


#-----------------------------------------------------------------
#Utilizar este codigo si sale un lefse diferente de los anteriores guardados 

##1. Cargar archivo phyloseq
#physeq_table = readRDS("physeq_table_definitivo")
physeq_table = physeq_table_definitivo
physeq_table <-  subset_samples (physeq_table, GROUP !="-")
physeq_table = subset_samples (physeq_table, TRACT == "Descending")



## 2. Colapsar phyloseq a nivel Género
physeq_genus <- tax_glom(
  physeq_table,
  taxrank = "Genus",
  NArm = TRUE
)

## 3. LEfSe a nivel Género
mm_lefse <- run_lefse(
  physeq_genus,
  group = "GROUP",
  taxa_rank = "Genus",
  kw_cutoff = 0.01
)

plot <- plot_ef_bar(mm_lefse) +
  scale_fill_manual(values = c("darkolivegreen4","mediumpurple4", "sienna3", "pink4")) +
  ggtitle("Genus")
plot

#-----------------------------------------------------------------

##HEATMAP
## 4. Extraer géneros significativos
marker_table <- mm_lefse@marker_table
lefse_genera <- unique(marker_table$feature)

## 5. Filtrar SOLO géneros LEfSe
genus_vector <- as.character(tax_table(physeq_genus)[, "Genus"])
taxa_to_keep <- taxa_names(physeq_genus)[genus_vector %in% lefse_genera]

physeq_lefse_genus <- prune_taxa(
  taxa_to_keep,
  physeq_genus
)

## 6. Abundancia relativa
physeq_lefse_rel <- transform_sample_counts(
  physeq_lefse_genus,
  function(x) x / sum(x)
)

## 7. Extraer matriz OTU y reemplazar hashes por nombres de géneros
otu_genus <- as.data.frame(t(otu_table(physeq_lefse_rel)))

# Reemplazar columnas por nombres de Género
colnames(otu_genus) <- as.character(tax_table(physeq_lefse_rel)[, "Genus"])

# Si hay géneros repetidos, sumar su abundancia
otu_genus <- otu_genus %>%
  rownames_to_column("Sample") %>%
  pivot_longer(-Sample, names_to = "Genus", values_to = "Abundance") %>%
  group_by(Sample, Genus) %>%
  summarise(Abundance = sum(Abundance), .groups = "drop") %>%
  pivot_wider(names_from = Genus, values_from = Abundance) %>%
  column_to_rownames("Sample")

## 8. Crear tabla de metabolitos (alineada)
## 8. Leer y preparar TABLA REAL de metabolitos
library(readr)

# 8.1 Leer archivo de metabolitos
metabolites_raw <- read.delim(
  "Descending.txt",
  sep = "\t",
  dec = ",",           # <--- Añade esto si tus números usan coma
  stringsAsFactors = FALSE
)

# Supongamos que tus metabolitos empiezan de la columna 2 en adelante
metabolites_raw <- metabolites_raw %>%
  mutate(across(-IDSAMPLE, function(x) {
    x <- gsub(",", ".", x) # Cambia coma por punto
    return(as.numeric(x))  # Convierte a número
  }))


# 8.2 Convertir "-" en NA
metabolites_raw[metabolites_raw == "-"] <- NA

# 8.3 Eliminar filas sin ID de muestra válido
metabolites_raw <- metabolites_raw %>%
  filter(IDSAMPLE != "-" & !is.na(IDSAMPLE))

# 8.4 Limpiar nombres de columnas (quitar unidades)
colnames(metabolites_raw) <- colnames(metabolites_raw) %>%
  gsub("\\(.*\\)", "", .) %>%   # elimina unidades
  gsub(" ", "_", .)             # espacios → "_"

# 8.5 Poner IDSAMPLE como nombre de fila
metabolites <- metabolites_raw %>%
  column_to_rownames("IDSAMPLE")

# 8.6 Convertir todo a numérico
metabolites <- metabolites %>%
  mutate(across(everything(), as.numeric))

# 8.7 Alinear muestras con la microbiota
common_samples <- intersect(
  rownames(otu_genus),
  rownames(metabolites)
)

otu_genus <- otu_genus[common_samples, ]
metabolites <- metabolites[common_samples, ]

## 9. Correlación Spearman Géneros ↔ Metabolitos
cor_res <- rcorr(
  as.matrix(cbind(otu_genus, metabolites)),
  type = "spearman"
)

## 10. Extraer matrices r y p
r_vals <- cor_res$r[colnames(otu_genus), colnames(metabolites)]
p_vals <- cor_res$P[colnames(otu_genus), colnames(metabolites)]

## 11. Crear matriz de asteriscos según el p-valor
sig_symbols <- matrix("", nrow = nrow(p_vals), ncol = ncol(p_vals))
rownames(sig_symbols) <- rownames(p_vals)
colnames(sig_symbols) <- colnames(p_vals)

sig_symbols[p_vals < 0.05 & p_vals >= 0.01] <- "*"
sig_symbols[p_vals < 0.01 & p_vals >= 0.001] <- "**"
sig_symbols[p_vals < 0.001] <- "***"

## 11.5 Eliminar filas/columnas con NA antes del heatmap

# Filas (géneros) sin NA
valid_rows <- apply(r_vals, 1, function(x) all(is.finite(x)))

# Columnas (metabolitos) sin NA
valid_cols <- apply(r_vals, 2, function(x) all(is.finite(x)))

r_vals_clean <- r_vals[valid_rows, valid_cols]
p_vals_clean <- p_vals[valid_rows, valid_cols]
sig_symbols_clean <- sig_symbols[valid_rows, valid_cols]

## 12. Heatmap de correlaciones con asteriscos (MATRICES LIMPIAS)
my_heatmap <- pheatmap(
  r_vals_clean,
  color = colorRampPalette(c("dodgerblue4","white","firebrick3"))(100),
  display_numbers = sig_symbols_clean,
  number_color = "white",
  fontsize_number = 30,
  cluster_rows = TRUE,
  cluster_cols = TRUE,
  main = "Metabolite-Gender Correlation (LEfSe)"
)

##Para descargar P-value y R2 en el mismo orden de las graficas
## 13. Estrarre l'ordine di Righe (Generi) e Colonne (Metaboliti)
# Gli indici riflettono la posizione dall'alto verso il basso e da sinistra a destra
row_order <- my_heatmap$tree_row$order
col_order <- my_heatmap$tree_col$order

## 14. Riordinare le matrici r e p
r_ordered <- r_vals_clean[row_order, col_order]
p_ordered <- p_vals_clean[row_order, col_order]

## 15. Esportazione in Excel (mantenendo l'ordine del heatmap)
library(writexl)
library(tibble)

# Converti in data frame mantenendo i nomi dei Generi come prima colonna
r_vals_df <- as.data.frame(r_ordered) %>%
  rownames_to_column(var = "Genus")

p_vals_df <- as.data.frame(p_ordered) %>%
  rownames_to_column(var = "Genus")

# Esporta i file finali
write_xlsx(r_vals_df, "r_value_0.01.xlsx")
write_xlsx(p_vals_df, "p_value_0.01.xlsx")



#-----------------------------------------------------------------
##Con este codigo descarga las tabla en orden alfabetico
##per scaricare le tabelle R e p-value
library(writexl)
library(dplyr)
library(tibble)

# Convertir matriz a data frame conservando los nombres de las filas
p_vals_df <- as.data.frame(p_vals) %>%
  rownames_to_column(var = "Genus")

# Ahora ya puedes exportarlo
write_xlsx(p_vals_df, "p_value0.01.xlsx")


# Convertir matriz a data frame conservando los nombres de las filas
r_vals_df <- as.data.frame(r_vals) %>%
  rownames_to_column(var = "Genus")

# Ahora ya puedes exportarlo
write_xlsx(r_vals_df, "r_value0.01.xlsx")

##-------------------------------------------------------------------------
