#carga de matrices y datos
library(readxl)
read_excel("datos decentes.xlsx")
library(readxl)
FQ1 <- read_excel("datos decentes.xlsx", 
                  sheet = "FQ1")
library(readxl)
FQ2 <- read_excel("datos decentes.xlsx", 
                  sheet = "FQ2")
library(readxl)
ICT1 <- read_excel("datos decentes.xlsx", 
                   sheet = "ICT1")
library(readxl)
ICT2 <- read_excel("datos decentes.xlsx", 
                   sheet = "ICT2")
#activacion de paquetes
library(readr)
library(scales)
library(vegan)
library(rioja)
library(factoextra)
library(usdm)
library(tidyr)
library(tidyverse)

FQ1  <- read_excel("datos decentes.xlsx", sheet = "FQ1")  %>% column_to_rownames("ID")
FQ2  <- read_excel("datos decentes.xlsx", sheet = "FQ2")  %>% column_to_rownames("ID")
ICT1 <- read_excel("datos decentes.xlsx", sheet = "ICT1") %>% column_to_rownames("ID")
ICT2 <- read_excel("datos decentes.xlsx", sheet = "ICT2") %>% column_to_rownames("ID")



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
#PARTE 1 SELECCION DE VARIABLES CON MENOR MULTICOLINEALIDAD
viffq1 <- vifstep(FQ1_limpio, th = 5)
viffq2 <- vifstep(FQ2_limpio, th = 5)
#valores del vif para las varoables adecuadas
knitr::kable(viffq1@results)
knitr::kable(viffq2@results)
#nombres de variables con vif<5
varvifffq1 <- viffq1@results$Variables
varvifffq2 <- viffq2@results$Variables
#datos de variables con vif<5
comFQICT1 <- subset(FQ1_limpio,select=varvifffq1) 
comFQICT2 <- subset(FQ2_limpio,select=varvifffq2)
#matriz de datos con las variables ambientales vif<5
knitr::kable(comFQICT1)
knitr::kable(comFQICT2)

# PARTE 2: determinacion del gradiente biologico
#Transformación de datos biológicos, correspondientes a los promedios de las abundancias de cada taxón (X) por estación a Log10 (X + 
logspp1 <- log(ICT1 + 1)
logspp2 <- log(ICT2 + 1)
varict1dca <- decorana(logspp1,iweigh = 1)
varict2dca <- decorana(logspp2,iweigh = 1)
#usa ACC por se los valores del DAC1 3.1118 >2
# se usa ACC por se los valores del DAC1 2.4701 >2

#PARTE 3: determinacion del gradiente ambiental

AmbTrans1 <- decostand(comFQICT1,"range",MARGIN = 2)
AmbTrans2 <- decostand(comFQICT2,"range",MARGIN = 2)

CCA_ICE1 <- cca(logspp1~Acidez+Cloruros+Alcalinidad+Sulfatos+Fosfatos+Amonio,data=AmbTrans1)
CCA_ICE2 <- cca(logspp2~Acidez+Cloruros+Alcalinidad+Sulfatos+Nitratos+NitrogenoT+Amonio,data=AmbTrans2)

plot(CCA_ICE1)
plot(CCA_ICE2)

x1 <-(CCA_ICE1$CCA$u[,1])
x2 <-(CCA_ICE2$CCA$u[,1])
ACC1Scale <- scales::rescale(x1, to = c(1, 10)) #reescala los puntajes extraidos en la linea anterior ed 1 a 10
ACC2Scale <- scales::rescale(x2, to = c(1, 10))
# presenta los valores obtenidos del gradiente ambiental por sitio
knitr::kable(ACC1Scale)
knitr::kable(ACC2Scale)

# PARTE 4: estimacion del ICE para cada sitio

fit1 <- WA(logspp1,ACC1Scale, tolDW = TRUE)
# fit2 <- WA(logspp2,ACC2Scale, tolDW = TRUE) # hay col 2, 4 y 9 con ceros, se acomoda a logspp22
# Ver cuales especies tienen abundancia total = 0
colSums(logspp2)
# Eliminar columnas con suma cero
logspp22 <- logspp2[, colSums(logspp2) > 0]
# Verificar cuantas especies quedaron
ncol(logspp22)
# Ahora si correr WA
fit2 <- WA(logspp22, ACC2Scale, tolDW = TRUE)

#valores optimos 
valores1 <- fit1$coefficients
valores2 <- fit2$coefficients
knitr::kable(valores1)
knitr::kable(valores2)
#obtener valores de ICE
val1 <- as.matrix(t(fit1$coefficients))
val2 <- as.matrix(t(fit2$coefficients))
abtransp1 <- as.data.frame(t(logspp1))
abtransp2 <- as.data.frame(t(logspp22))
#procede a calcular el ICE
#2021
numerador1 <- as.matrix(val1[1,]*val1[2,])*abtransp1
denominador1 <- as.matrix(val1[2,])*abtransp1
#2023
numerador2 <- as.matrix(val2[1,]*val2[2,])*abtransp2
denominador2 <- as.matrix(val2[2,])*abtransp2
ICE1 <- colSums(numerador1)/colSums(denominador1)
ICE2 <- colSums(numerador2)/colSums(denominador2)
knitr::kable(ICE1)
knitr::kable(ICE2)

#PARTE 5: agrupamiento de los sitios

#clustering
variprinc1 <- comFQICT1[,1]
variprinc2<- comFQICT2[,1]
dataICE1  <- cbind(variprinc1,ICE1) #union de la variable ambiental y los valores ICE en una tabla
dataICE2<- cbind(variprinc2,ICE2)
clusteraverage1 <- hclust(dist(dataICE1), method = "average")
clusteraverage2 <- hclust(dist(dataICE2), method = "average")

## ------------------------------------------------------------
## hc        : objeto hclust (ej. clusteraverage1)
## k         : número de grupos (usa el mismo k que en tu PARTE 6)
## colores   : color de relleno para cada grupo (en orden de izquierda
##             a derecha tal como quedan las hojas en el dendrograma)
## titulo    : título del gráfico
## y_label_frac : a qué fracción de la altura máxima poner el texto
##                "Group X" (ajusta si queda muy arriba/abajo)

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

## ------------------------------------------------------------
## Genera los dos dendrogramas (usa el mismo k=3 de tu PARTE 6)
## ------------------------------------------------------------
p_dend1 <- dendro_grupos(clusteraverage1, k = 3, titulo = "Clustering 2021")
p_dend2 <- dendro_grupos(clusteraverage2, k = 3, titulo = "Clustering 2023")

print(p_dend1)
print(p_dend2)

ggsave("Dendrograma_2021.png", p_dend1, width = 9, height = 6, dpi = 300)
ggsave("Dendrograma_2023.png", p_dend2, width = 9, height = 6, dpi = 300)


#PARTE 6
#  estimaciones de media, desviación estándar, mínimo y máximo del valor ICE en cada uno de los grupos que se consideren conformados
cluster1 <- cutree(clusteraverage1,k=3)
cluster2 <- cutree(clusteraverage2,k=3)
datarangos1 <- as.data.frame(cbind(cluster1,ICE1))
datarangos2 <- as.data.frame(cbind(cluster2,ICE2))

datarangos1 %>%group_by(cluster1)%>%summarise(media = mean(ICE1),DE =sd(ICE1), min = min(ICE1), MAX= max(ICE1), n = n())
datarangos2 %>%group_by(cluster2)%>%summarise(media = mean(ICE2),DE =sd(ICE2), min = min(ICE2), MAX= max(ICE2), n = n())

