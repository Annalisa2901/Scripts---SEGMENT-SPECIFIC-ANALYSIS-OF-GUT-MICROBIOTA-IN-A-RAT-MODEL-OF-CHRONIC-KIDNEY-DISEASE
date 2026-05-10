
library(phyloseq)

physeq_table_definitivo <- readRDS("physeq_table_definitivo.rds")
physeq_table = physeq_table_definitivo
physeq_table <-  subset_samples (physeq_table, GROUP != "-")

# Extraer la tabla taxonómica
tax <- as.data.frame(tax_table(physeq_table_definitivo))

# Número de phyla diferentes (sin contar NA)
length(unique(na.omit(tax$Phylum)))
tax$Phylum
unique(tax$Phylum)


library(phyloseq)
library(dplyr)

tax <- as.data.frame(tax_table(physeq_table_definitivo))

tax <- tax %>%
  mutate(Gram = case_when(
    Phylum %in% c("Firmicutes", "Actinobacteriota") ~ "Gram positive",
    Phylum %in% c("Proteobacteria", "Bacteroidota", "Verrucomicrobiota",
                  "Desulfobacterota", "Cyanobacteria") ~ "Gram negative",
    TRUE ~ NA_character_
  ))

tax_table(physeq_table_definitivo) <- tax_table(as.matrix(tax))

#Prueba para comprobar el porcentaje de cada categoria Gram
# 1. Transformar a abundancia relativa (opcional pero recomendado)
ps_rel <- transform_sample_counts(physeq_table_definitivo, function(x) x / sum(x))

# 2. Extraer datos en formato largo
df <- psmelt(ps_rel)

# 3. Sumar abundancia por GROUP y Gram
resumen_gram <- df %>%
  group_by(GROUP, Gram) %>%
  summarise(Abundancia = sum(Abundance), .groups = "drop")

resumen_gram


##GRAFICO
library(phyloseq)
library(dplyr)
library(ggplot2)

# --- 1. PREPARACIÓN DE DATOS ---
physeq_table <- physeq_table_definitivo
physeq_table <- subset_samples(physeq_table, GROUP != "-") #& TRACT == "Rectum"

# Extraer abundancia absoluta de Gram negativas
df_fp <- physeq_table %>%
  tax_glom(taxrank = "Phylum") %>% # agrupar por Gram / Phylum
  psmelt() %>%                  # SIN transformar a relativa
  filter(Phylum == "Firmicutes")   # solo Gram negativas Gram == "Gram negative" / especifico phylum (es. protobacteria)

# --- 2. TEST ESTADÍSTICO ---
# Se realiza sobre los datos originales (df_fp) para comparar distribuciones
test <- wilcox.test(Abundance ~ GROUP, data = df_fp)
pval <- signif(test$p.value, 3)

# --- 3. RESUMEN PARA EL GRÁFICO ---
df_summary <- df_fp %>%
  group_by(GROUP) %>%
  summarise(
    mean_abund = mean(Abundance),
    sd_abund   = sd(Abundance),
    .groups = "drop"
  ) %>%
  mutate(ymax = mean_abund + sd_abund) # Importante para las barras de error

# --- 4. CONFIGURACIÓN ESTÉTICA ---
fill_cols <- c("darkolivegreen3","mediumpurple1") 
line_cols <- c("darkolivegreen","mediumpurple4")   # Bordes oscuros
y_bracket <- max(df_summary$ymax) * 1.15 # Altura de la llave de significancia

# --- 5. GRÁFICO FINAL OPTIMIZADO ---
ggplot(df_summary, aes(x = GROUP, y = mean_abund, fill = GROUP, color = GROUP)) +
  # Barras con borde grueso (linewidth reemplaza a size en versiones nuevas)
  geom_bar(stat = "identity", width = 0.6, linewidth = 1.2) +
  
  # Error bars solo hacia arriba (T-style)
  geom_errorbar(aes(ymin = mean_abund, ymax = ymax), 
                width = 0.2, color = "black", linewidth = 0.8) +
  
  # Bracket (llave) de significancia
  annotate("path",
           x = c(1, 1, 2, 2),
           y = c(y_bracket * 0.95, y_bracket, y_bracket, y_bracket * 0.95),
           color = "black", linewidth = 0.7) +
  
  # Texto del P-valor del test de Wilcoxon
  annotate("text", x = 1.5, y = y_bracket * 1.1, 
           label = paste0("Wilcoxon, p = ", pval), 
           size = 4.5, fontface = "italic", color = "black") +
  
  # Escalas y colores
  scale_fill_manual(values = fill_cols) +
  scale_color_manual(values = line_cols) +
  scale_y_continuous(expand = expansion(mult = c(0, 0.2))) + # Espacio extra arriba para el p-val
  
  # Etiquetas y Tema
  labs(
    title = expression(italic("Firmicutes")),
    x = NULL,
    y = "Absolute abundance"
  ) +
  theme_classic(base_size = 14) +
  theme(
    plot.title = element_text(hjust = 0.5),
    axis.text.x = element_text(color = "black", face = "bold"),
    axis.text.y = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.8),
    legend.position = "none"
  )


