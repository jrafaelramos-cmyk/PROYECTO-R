#INICIO DE TODO 
#correlacion de spearman
library(corrplot)
#activacion de paquetes
library(readr)
library(scales)
library(vegan)
library(rioja)
library(factoextra)
library(usdm)
library(tidyr)
library(tidyverse)
library(ggplot2)
library(ggrepel)
library(dplyr)
library(tibble)
library(stringr)

FQ1  <- read_excel("datos decentes.xlsx", sheet = "FQ1")  %>% column_to_rownames("ID")
FQ2  <- read_excel("datos decentes.xlsx", sheet = "FQ2")  %>% column_to_rownames("ID")

FQ1_limpio <- data.frame(
  lapply(FQ1, function(col) {
    as.numeric(gsub(",", ".", as.character(col), fixed = TRUE))
  }),
  row.names = rownames(FQ1),
  check.names = FALSE
)
FQ2_limpio <- data.frame(
  lapply(FQ2, function(col) {
    as.numeric(gsub(",", ".", as.character(col), fixed = TRUE))
  }),
  row.names = rownames(FQ2),
  check.names = FALSE
)



ICT1 <- read_excel("datos decentes.xlsx", sheet = "ICT1") %>% column_to_rownames("ID")
ICT2 <- read_excel("datos decentes.xlsx", sheet = "ICT2") %>% column_to_rownames("ID")


#VERIFICAR VARIABLES QUE NO SEAN REDUNDANTES

matriz_cor1 <- cor(FQ1_limpio[, sapply(FQ1_limpio, is.numeric)])

corrplot(matriz_cor1,
         method = "number",
         type = "upper",
         number.cex = 0.65,
         tl.cex = 0.7,
         tl.col = "black",
         tl.srt = 45)
matriz_cor2 <- cor(FQ2_limpio[, sapply(FQ2_limpio, is.numeric)])

corrplot(matriz_cor2,
         method = "number",
         type = "upper",
         number.cex = 0.65,
         tl.cex = 0.7,
         tl.col = "black",
         tl.srt = 45)


viffq2021 <- vifstep(FQ1_limpio, th = 5)
viffq2023 <- vifstep(FQ2_limpio, th = 5)

tabla_vif_2021 <- viffq2021@results %>% rename(VIF_2021 = VIF)
tabla_vif_2023 <- viffq2023@results %>% rename(VIF_2023 = VIF)

tabla_comparativa <- full_join(tabla_vif_2021, tabla_vif_2023, by = "Variables") %>%
  rename(Variable = Variables)

kable(tabla_comparativa, digits = 2,
      col.names = c("Variable", "2021", "2023"),
      caption = "Comparación de VIF por año") %>%
  kable_styling(bootstrap_options = c("striped", "bordered"), full_width = FALSE) %>%
  row_spec(0, bold = TRUE, background = "#4472c4", color = "white")




 #AGRUPAR LAS VARIABLES EN UN DATAFRAME

varv2021 <- viffq2021@results$Variables
varv2023 <- viffq2023@results$Variables
#datos de variables con vif<5
comFQICT2021 <- subset(FQ1_limpio,select=varv2021) 
comFQICT2023 <- subset(FQ2_limpio,select=varv2023)
#matriz de datos con las variables ambientales vif<5
knitr::kable(comFQICT2021)
knitr::kable(comFQICT2023)

# PARTE 2: determinacion del gradiente biologico
#Transformación de datos biológicos, correspondientes a los promedios de las abundancias de cada taxón (X) por estación a Log10 (X + 
logspp2021 <- log(ICT1 + 1)
logspp2023 <- log(ICT2 + 1)
varict2021dca <- decorana(logspp2021,iweigh = 1) #1.282 rda
varict2023dca <- decorana(logspp2023,iweigh = 1) #5.0485 ACC

#PARTE 3: determinacion del gradiente ambiental

AmbTrans2021 <- decostand(comFQICT2021,"range",MARGIN = 2)
AmbTrans2023 <- decostand(comFQICT2023,"range",MARGIN = 2)

RDA_ICE1 <- rda(logspp2021~Acidez+Cloruros+Alcalinidad+Sulfatos+Fosfatos+Amonio,data=AmbTrans2021)
CCA_ICE2 <- cca(logspp2023~Acidez+Cloruros+Alcalinidad+Sulfatos+Nitratos+NitrogenoT+Amonio,data=AmbTrans2023)

-------------------#GRAFICAR MODELOS-----------------
plot_ordenacion <- function(modelo, titulo = "", tipo_eje = "RDA") {
  
  ## --- Scores (funciona igual para rda y cca) ---
  sitios <- as.data.frame(scores(modelo, display = "sites", scaling = 2)) %>%
    rownames_to_column("Sitio")
  
  especies <- as.data.frame(scores(modelo, display = "species", scaling = 2)) %>%
    rownames_to_column("Taxon") %>%
    mutate(Genero = word(Taxon, 1))
  
  ambiente <- as.data.frame(scores(modelo, display = "bp", scaling = 2)) %>%
    rownames_to_column("Variable")
  
  ## --- Nombres de columnas de eje (RDA1/RDA2 o CCA1/CCA2 según el modelo) ---
  eje1 <- names(sitios)[2]
  eje2 <- names(sitios)[3]
  
  ## --- % varianza explicada (constrained) por eje ---
  eig_restr <- modelo$CCA$eig
  var_total <- sum(modelo$CA$eig, modelo$CCA$eig)
  var_exp   <- round(100 * eig_restr / var_total, 1)
  
  ## --- Reescalar flechas ambientales al tamaño de la nube de puntos ---
  rango_pts <- max(abs(c(sitios[[eje1]], sitios[[eje2]],
                         especies[[eje1]], especies[[eje2]])))
  rango_amb <- max(abs(c(ambiente[[eje1]], ambiente[[eje2]])))
  mult <- 0.85 * rango_pts / rango_amb
  ambiente <- ambiente %>%
    mutate(across(c(all_of(eje1), all_of(eje2)), ~ . * mult))
  
  ## --- Gráfico ---
  ggplot() +
    geom_hline(yintercept = 0, linetype = "dashed", color = "grey60") +
    geom_vline(xintercept = 0, linetype = "dashed", color = "grey60") +
    
    # Sitios
    geom_point(data = sitios, aes(.data[[eje1]], .data[[eje2]]),
               shape = 16, color = "black", size = 2.3) +
    geom_text_repel(data = sitios, aes(.data[[eje1]], .data[[eje2]], label = Sitio),
                    size = 3, color = "grey25", max.overlaps = Inf,
                    segment.size = 0.2, segment.color = "grey60",
                    box.padding = 0.3, min.segment.length = 0) +
    
    # Especies (taxones), un color por género
    geom_point(data = especies, aes(.data[[eje1]], .data[[eje2]], color = Genero),
               size = 2.6) +
    geom_text_repel(data = especies, aes(.data[[eje1]], .data[[eje2]],
                                         label = Taxon, color = Genero),
                    size = 3, fontface = "italic", max.overlaps = Inf,
                    segment.size = 0.2, box.padding = 0.35,
                    min.segment.length = 0, show.legend = FALSE) +
    
    # Variables ambientales
    geom_segment(data = ambiente, aes(x = 0, y = 0,
                                      xend = .data[[eje1]], yend = .data[[eje2]]),
                 arrow = arrow(length = unit(0.2, "cm")),
                 color = "black", linewidth = 0.6) +
    geom_text_repel(data = ambiente, aes(.data[[eje1]], .data[[eje2]], label = Variable),
                    color = "black", fontface = "bold", size = 3.3,
                    max.overlaps = Inf, min.segment.length = 0) +
    
    scale_color_viridis_d(option = "turbo", name = "Género") +
    labs(title = titulo,
         x = paste0(eje1, " (", var_exp[1], "%)"),
         y = paste0(eje2, " (", var_exp[2], "%)")) +
    theme_bw(base_size = 12) +
    theme(panel.grid = element_blank(),
          legend.text = element_text(face = "italic"))
}

p_rda2021 <- plot_ordenacion(RDA_ICE1, titulo = "RDA 2021")
p_cca2023 <- plot_ordenacion(CCA_ICE2, titulo = "CCA 2023")
print(p_rda2021)
print(p_cca2023)


---------------------#----------------
x1 <-(RDA_ICE1$CCA$u[,1])
x2 <-(CCA_ICE2$CCA$u[,1])
RDA2021Scale <- scales::rescale(x1, to = c(1, 10)) #reescala los puntajes extraidos en la linea anterior ed 1 a 10
ACC2023Scale <- scales::rescale(x2, to = c(1, 10))
# presenta los valores obtenidos del gradiente ambiental por sitio
knitr::kable(RDA2021Scale)
knitr::kable(ACC2023Scale)

# PARTE 4: estimacion del ICE para cada sitio

fit2021 <- WA(logspp2021,RDA2021Scale, tolDW = TRUE)
# fit2 <- WA(logspp2,ACC2Scale, tolDW = TRUE) # hay col 2, 4 y 9 con ceros, se acomoda a logspp22
# Ver cuales especies tienen abundancia total = 0
colSums(logspp2023)
# Eliminar columnas con suma cero
logspp20233 <- logspp2023[, colSums(logspp2023) > 0]
# Verificar cuantas especies quedaron
#ncol(logspp20233)
# Ahora si correr WA
fit2023 <- WA(logspp20233, ACC2023Scale, tolDW = TRUE)

#valores optimos 
valores2021 <- fit2021$coefficients
valores2023 <- fit2023$coefficients
knitr::kable(valores2021)
knitr::kable(valores2023)
performance(fit2021)
performance(fit2023)

#obtener valores de ICE
val2021 <- as.matrix(t(fit2021$coefficients))
val2023 <- as.matrix(t(fit2023$coefficients))
abtransp2021 <- as.data.frame(t(logspp2021))
abtransp2023 <- as.data.frame(t(logspp20233))
#procede a calcular el ICE
#2021
numerador2021 <- as.matrix(val2021[1,]*val2021[2,])*abtransp2021
denominador2021 <- as.matrix(val2021[2,])*abtransp2021
#2023
numerador2023 <- as.matrix(val2023[1,]*val2023[2,])*abtransp2023
denominador2023 <- as.matrix(val2023[2,])*abtransp2023
#ICE
ICE2021 <- colSums(numerador2021)/colSums(denominador2021)
ICE2023 <- colSums(numerador2023)/colSums(denominador2023)
knitr::kable(ICE2021)
knitr::kable(ICE2023)

#PARTE 5: agrupamiento de los sitios


#2021
for (v in c("Acidez","Cloruros","Alcalinidad","Sulfatos","Fosfatos","Amonio")) {
  m <- lm(ICE2021 ~ comFQICT2021[[v]])
  cat(v, "R2 =", round(summary(m)$r.squared, 3),
          " p =", round(summary(m)$coefficients[2,4], 3), "\n")
  }
#clustering
variprinc2021 <- comFQICT2021[,3]
dataICE2021  <- cbind(variprinc2021,ICE2021)
clusteraverage2021 <- hclust(dist(dataICE2021), method = "average")
dendro_grupos <- function(hc, k = 3,
                          colores = c("#F2A9A0", "#EFE39A", "#B7D9A6"),
                          titulo = "",
                          y_label_frac = 0.33) {
  ## posición (x) de cada grupo en el eje de hojas, para centrar el texto
  ord   <- hc$order
  clust <- cutree(hc, k = k)[ord]                 # grupo de cada hoja, en orden del dendrograma
  pos   <- data.frame(x = seq_along(ord), grupo = clust)
  centros <- aggregate(x ~ grupo, data = pos, FUN = function(v) mean(range(v)))
  
  ## nombres de grupo en el MISMO orden en que aparecen de izq. a der.
  centros <- centros[order(centros$x), ]
  centros$nombre <- paste("Group", seq_len(nrow(centros)))
  
  y_texto <- max(hc$height) * y_label_frac
  altura_max <- max(hc$height)
  lower_rect <- -0.05 * altura_max
  y_min_plot <- -0.20 * altura_max
  fviz_dend(hc,
            k = k,
            k_colors   = colores,
            rect       = TRUE,
            rect_fill  = TRUE,
            rect_border = colores,
            lower_rect = lower_rect,
            color_labels_by_k = FALSE,
            label_cols = "black",
            cex   = 0.8,
            main  = titulo,
            ylab  = "Distance",
            xlab  = "") +
    annotate("text",
             x = centros$x, y = y_texto,
             label = centros$nombre,
             size = 4.2, fontface = "plain") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          plot.title  = element_text(hjust = 0.5),
          plot.margin = margin(t=5, r=15, b=25, l=5))
}
p_dend1 <- dendro_grupos(clusteraverage2021, k = 3, titulo = "Clustering 2021")
print(p_dend1)


#2023
#QUE VARIABLES ES MEJOR
for (v in c("Acidez","Cloruros","Alcalinidad","Sulfatos","Nitratos","NitrogenoT", "Amonio")) {
  m <- lm(ICE2023 ~ comFQICT2023[[v]])
  cat(v, "R2 =", round(summary(m)$r.squared, 3), 
      " p =", round(summary(m)$coefficients[2,4], 3), "\n")
  }
variprinc2023<- comFQICT2023[,2]
dataICE2023<- cbind(variprinc2023,ICE2023)
clusteraverage2023 <- hclust(dist(dataICE2023), method = "average")

dendro_grupos <- function(hc, k = 3,
                          colores = c("#B7D9A6", "#F2A9A0", "#EFE39A"),
                          titulo = "",
                          y_label_frac = 0.33) {
  ## posición (x) de cada grupo en el eje de hojas, para centrar el texto
  ord   <- hc$order
  clust <- cutree(hc, k = k)[ord]                 # grupo de cada hoja, en orden del dendrograma
  pos   <- data.frame(x = seq_along(ord), grupo = clust)
  centros <- aggregate(x ~ grupo, data = pos, FUN = function(v) mean(range(v)))
  
  ## nombres de grupo en el MISMO orden en que aparecen de izq. a der.
  centros <- centros[order(centros$x), ]
  centros$nombre <- paste("Group", seq_len(nrow(centros)))
  
  y_texto <- max(hc$height) * y_label_frac
  altura_max <- max(hc$height)
  lower_rect <- -0.05 * altura_max
  y_min_plot <- -0.20 * altura_max
  fviz_dend(hc,
            k = k,
            k_colors   = colores,
            rect       = TRUE,
            rect_fill  = TRUE,
            rect_border = colores,
            lower_rect = lower_rect,
            color_labels_by_k = FALSE,
            label_cols = "black",
            cex   = 0.8,
            main  = titulo,
            ylab  = "Distance",
            xlab  = "") +
    annotate("text",
             x = centros$x, y = y_texto,
             label = centros$nombre,
             size = 4.2, fontface = "plain") +
    theme(axis.text.x = element_text(angle = 90, vjust = 0.5, hjust = 1),
          plot.title  = element_text(hjust = 0.5),
          plot.margin = margin(t=5, r=15, b=25, l=5))
}
p_dend2 <- dendro_grupos(clusteraverage2023, k = 3, titulo = "Clustering 2023")
print(p_dend2)


#PARTE 6
#  estimaciones de media, desviación estándar, mínimo y máximo del valor ICE en cada uno de los grupos que se consideren conformados
cluster2021 <- cutree(clusteraverage2021,k=3)
cluster2023 <- cutree(clusteraverage2023,k=3)
datarangos2021 <- as.data.frame(cbind(cluster2021,ICE2021))
datarangos2023 <- as.data.frame(cbind(cluster2023,ICE2023))

datarangos2021 %>%group_by(cluster2021)%>%summarise(media = mean(ICE2021),DE =sd(ICE2021), min = min(ICE2021), MAX= max(ICE2021), n = n())
datarangos2023 %>%group_by(cluster2023)%>%summarise(media = mean(ICE2023),DE =sd(ICE2023), min = min(ICE2023), MAX= max(ICE2023), n = n())

