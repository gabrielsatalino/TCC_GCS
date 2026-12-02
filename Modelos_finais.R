library(tidyverse)
library(lmerTest)
library(AICcmodavg)
library(lme4)
library(ggplot2)
library(ggridges)
library(broom.mixed)
library(wesanderson)
library(forcats)
library(scales)
library(ggsci)
library(viridisLite)
library(patchwork)
library(ggh4x)
library(rstatix)

#setwd("C:/Users/Microsoft/Desktop/IC/Riv_Fish_Data")

dados <- read.csv("StabilityAnalysis_BySeries.csv")

length(unique(dados$TimeSeriesID))

#Tirar o log das variáveis resposta
dados = dados |>
  mutate(CVc = exp(log_CVc))

dados = dados |>
  mutate(CVe = exp(log_CVe))

dados = dados |>
  mutate(Delta = exp(log_Delta))

dados = dados |>
  mutate(Psi = exp(log_Psi))

dados = dados |>
  mutate(omega = exp(log_omega)) 


#Paleta de cores (gráficos)

paletawes <- wes_palette(n = 2, name = "GrandBudapest1")

#Modelos preditoras numéricas: 4 modelos para cada var, resposta: nulo, invasão, conectividade e global

#Teste de correlação de Pearson
library(rstatix)

pearson_cor_geral <- dados %>%
  select(s_inv_prevalence,
                 s_inv_persistence,
                 s_inv_rich,
                 s_inv_rel_abund,
                 b_net_elongation,
                 b_drainage_density,
                 s_upland_skm,
                 s_net_position,
                 s_spat_btw,
                 CVTemp,
                 CVlogQ) %>% 
  cor_test(method = "pearson") |>
  #rodar filter() dps
  filter(pearson_cor_geral$cor != 1)

print(pearson_cor_geral)

pearson_cor_inv <- dados %>%
select(s_inv_prevalence, s_inv_persistence, s_inv_rich, s_inv_rel_abund) %>% 
cor_test(method = "pearson") |>
  #rodar filter() dps
  filter(pearson_cor_inv$cor != 1)

  # Relação moderada entre prevalência e riqueza de invasoras

View(pearson_cor_inv)

pearson_cor_connect <- dados %>%
  select(b_net_elongation, b_drainage_density, s_upland_skm, s_net_position, s_spat_btw) %>% 
  cor_test(method = "pearson") |> 
  #rodar filter() dps
  filter(pearson_cor_connect$cor != 1)

  # Nenhuma correlação moderada ou forte entre as variáveis de conectividade

View(pearson_cor_connect)

pearson_cor_amb <- dados %>%
  select(CVTemp, CVlogQ) %>% 
  cor_test(method = "pearson")

pearson_cor_amb
# Correlação negativa fraca

#Variabilidade temporal total da comunidade (CVc)################
#Nulo

library(lmerTest)

mod_nullCVc <- lmer(
  nat_logCVc ~ 1 + s_nat_rich_full + (1 | HydroBasin) + (1 | Country),
  data = dados,
  weights = w,
  REML = FALSE
)

summary(mod_nullCVc)

#Invasão

mod_invCVc <- lmer(
  nat_logCVc ~ s_inv_prevalence + s_inv_persistence + s_inv_rich + s_inv_rel_abund + (1 | HydroBasin) + (1 | Country),
  data = dados,
  weights = w,
  REML = FALSE
)

summary(mod_invCVc)

#Ambiente

mod_ambCVc <- lmer(
  nat_logCVc ~ CVTemp + CVlogQ + s_nat_rich_full + (1 | HydroBasin) + (1 | Country),
  data = dados,
  weights = w,
  REML = FALSE
)

summary(mod_ambCVc)

#Conectividade

#Fazer scale

mod_conectCVc <- lmer(
  nat_logCVc ~ b_net_elongation + b_drainage_density + s_upland_skm + s_net_position + s_spat_btw + s_nat_rich_full + (1 | HydroBasin) + (1 | Country),
  data = dados,
  weights = w,
  REML = FALSE,
)

summary(mod_connectCVc)

#Global

#Fazer scale

mod_globalCVc <- lmer(
  nat_logCVc ~ s_inv_prevalence + s_inv_persistence + s_inv_rich + s_inv_rel_abund + b_net_elongation + b_drainage_density + s_upland_skm + s_net_position + s_spat_btw + CVTemp + CVlogQ + s_nat_rich_full + (1 | HydroBasin) + (1 | Country),
  data = dados,
  weights = w,
  REML = FALSE
)

summary(mod_globalCVc)

#AICC

aictab(c(mod_nullCVc, mod_invCVc, mod_conectCVc, mod_globalCVc, mod_ambCVc, mod_conect_amb_CVc))

#O melhor modelo foi...

summary(mod_globalCVc)

performance::r2(mod_globalCVc)


#Gráfico preditora mais explicativa (Sem escala / s_inv_rich)

dados |>
  ggplot(aes(x = s_inv_rich, y = CVc)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", color = paletawes[2]) +
  labs(title = "Variabilidade temporal da comunidade vs. tempo de introdução") +
  theme_minimal()


#Variabilidade temporal populacional (CVe)##############
#tirar s_nat_rich_covar do melhor modelo

#Nulo
mod_nullCVe <- lmer(
  log_CVe ~ 1 + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)


#Invasão

mod_invCVe <- lmer(
  log_CVe ~ s_inv_rel_abund_z + yrs_with_intro_z + s_inv_rich_z + (1 | HYBAS_ID),
    data = dados_parc_amb,
    REML = FALSE
)

#Ambiente

mod_ambCVe <- lmer(
  log_CVe ~ CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

summary(mod_ambCVe)

#Conectividade

mod_conectCVe <- lmer(
  log_CVe ~ b_spat_wc_mean_z + s_spat_btw_z + s_nat_rich_covar + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE)

#Conectividade + Ambiente

mod_conect_amb_CVe <- lmer(
  log_CVe ~ b_spat_wc_mean_z + s_spat_btw_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE)


#Global

mod_globalCVe <- lmer(
  log_CVe ~ yrs_with_intro_z + s_inv_rich_z + s_inv_rel_abund_z + b_spat_wc_mean_z +  s_spat_btw_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE)

#AICC

aictab(c(mod_nullCVe, mod_invCVe, mod_conectCVe, mod_ambCVe, mod_globalCVe, mod_conect_amb_CVe))

#O melhor modelo foi o mod_invCVe

summary(mod_invCVe)

performance::r2(mod_invCVe)

#O melhor modelo foi o mod_invCVe

summary(mod_globalCVe)

performance::r2(mod_globalCVe)

#Gráfico preditora mais explicativa (Sem escala / yrs_with_intro)

dados |>
  ggplot(aes(x = yrs_with_intro, y = CVe)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", color = paletawes[2]) +
  labs(title = "Variabilidade populacional vs. tempo de introdução") +
  theme_minimal()



#Efeito dominância (Delta)##############
#tirar s_nat_rich_covar do melhor modelo

#Nulo

mod_nullDelta <- lmer(
  log_Delta ~ 1 + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Invasão

mod_invDelta <- lmer(
  log_Delta ~ s_inv_rel_abund_z + yrs_with_intro_z + s_inv_rich_z + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

mod_invDelta_plot <- lmer(
  log_Delta ~ s_inv_rel_abund_z + yrs_with_intro_z + s_inv_rich_z + s_nat_rich_covar + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Ambiente

mod_ambDelta <- lmer(
  log_Delta ~ CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Conectividade

mod_conectDelta <- lmer(
  log_Delta ~ s_spat_btw_z + b_spat_wc_mean_z + s_nat_rich_covar + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Conectividade + ambiente

mod_conect_amb_Delta <- lmer(
  log_Delta ~ s_spat_btw_z + b_spat_wc_mean_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Global

mod_globalDelta <- lmer(
log_Delta ~ yrs_with_intro_z + s_inv_rich_z + s_inv_rel_abund_z  + b_spat_wc_mean_z +  s_spat_btw_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
data = dados_parc_amb,
REML = FALSE
)

#AICC

aictab(c(mod_nullDelta, mod_invDelta, mod_conectDelta, mod_ambDelta, mod_globalDelta, mod_conect_amb_Delta))

#O melhor modelo foi o mod_invDelta

summary(mod_invDelta)

performance::r2(mod_invDelta)

#O melhor modelo foi o mod_invDelta

summary(mod_globalDelta)

performance::r2(mod_globalDelta)


#explorar se as dominantes são nativas ou não (não-nativas estão no top 3?)



#Gráfico preditora mais explicativa (1) (Sem escala / yrs_with_intro)

dados |>
  ggplot(aes(x = yrs_with_intro, y = Delta)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", color = paletawes[2]) +
  labs(title = "Efeito dominância vs. tempo de introdução") +
  theme_minimal()

#Gráfico preditora mais explicativa (2) (Sem escala / s_inv_rich)

dados |>
  ggplot(aes(x = s_inv_rich, y = Delta)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", color = paletawes[2]) +
  labs(title = "Efeito dominância vs. riqueza de não-nativas") +
  theme_minimal()

#Efeito assincronia (Psi)#################

#Nulo

mod_nullPsi <- lmer(
  log_Psi ~ 1 + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)
  
#Invasão

mod_invPsi <- lmer(log_Psi ~ s_inv_rel_abund_z + yrs_with_intro_z + s_inv_rich_z + s_nat_rich_covar + (1 | HYBAS_ID),
                   data = dados_parc_amb,
                   REML = FALSE
                   )
#Ambiente

mod_ambPsi <- lmer(
  log_Psi ~ CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Conectividade

mod_conectPsi <- lmer(
  log_Psi ~ s_spat_btw_z + b_spat_wc_mean_z + s_nat_rich_covar + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Conectividade + amb

mod_conect_ambPsi <- lmer(
  log_Psi ~ s_spat_btw_z + b_spat_wc_mean_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)


#Global

mod_globalPsi <- lmer(log_Psi ~ yrs_with_intro_z + s_inv_rich_z + s_inv_rel_abund_z  + b_spat_wc_mean_z +  s_spat_btw_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
                      data = dados_parc_amb,
                      REML = FALSE
                      )

#AICC

aictab(c(mod_nullPsi, mod_invPsi, mod_conectPsi, mod_ambPsi, mod_globalPsi, mod_conect_ambPsi))

#O melhor modelo foi o mod_nullPsi, mas mod_invPsi teve valor de Delta_AICc = 1.65.

summary(mod_globalPsi)

summary(mod_invPsi)

performance::r2(mod_globalPsi)

performance::r2(mod_invPsi)

#Gráfico preditora mais explicativa  (Sem escala / yrs_with_intro)

dados |>
  ggplot(aes(x = yrs_with_intro, y = Psi)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", color = paletawes[2]) +
  labs(title = "Efeito assincronia vs. tempo de introdução") +
  theme_minimal()


#Efeito diversidade (omega)##################

#Pensar efeito da riqueza de nativas

#Nulo
mod_nullomega <- lmer(
  log_omega ~ 1 + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Invasão

mod_invomega <- lmer(
  log_omega ~ s_inv_rich_z + yrs_with_intro_z + s_inv_rel_abund_z + s_nat_rich_covar + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
  )


mod_invomega2 <- lmer(
  log_omega ~  s_nat_rich_covar + (1 | HYBAS_ID),
  data = dados,
  REML = FALSE
)

summary(mod_invomega2)

#Ambiente

mod_ambomega <- lmer(
  log_omega ~ CVTemp + CVlogQ + (1 | HYBAS_ID),
  data = dados_parc_amb,
  REML = FALSE
)

#Conectividade

mod_conectomega <- lmer(log_omega ~ s_spat_btw_z + b_spat_wc_mean_z + s_nat_rich_covar + (1 | HYBAS_ID),
                           data = dados_parc_amb,
                           REML = FALSE)

#Conectividade + amb

mod_conectambomega <- lmer(log_omega ~ s_spat_btw_z + b_spat_wc_mean_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
                        data = dados_parc_amb,
                        REML = FALSE)



#Global

mod_globalomega <- lmer(log_omega ~ yrs_with_intro_z + s_inv_rich_z + s_inv_rel_abund_z  + b_spat_wc_mean_z +  s_spat_btw_z + s_nat_rich_covar + CVTemp + CVlogQ + (1 | HYBAS_ID),
                        data = dados_parc_amb,
                        REML = FALSE)

#AICC

aictab(c(mod_nullomega, mod_invomega, mod_conectomega, mod_ambomega, mod_globalomega, mod_conectambomega))

#O melhor modelo foi o mod_invomega (Valor de AICcWt = 1)

summary(mod_invomega)

summary(mod_globalomega)

performance::r2(mod_globalomega)


#Gráfico preditora mais explicativa  (Sem escala / yrs_with_intro)

dados |>
  ggplot(aes(x = yrs_with_intro, y = omega)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", color = paletawes[2]) +
  labs(title = "Efeito diversidade vs. tempo de introdução") +
  theme_minimal()


#Gráfico para futuras análises (s_nat_rich_covar)

dados |>
  ggplot(aes(x = s_nat_rich_covar, y = omega)) +
  geom_point(alpha = 0.4) +
  geom_smooth(method = "lm", color = paletawes[2]) +
  labs(title = "Efeito diversidade vs. riqueza de nativas") +
  theme_minimal()


#Gráficos finais

# Função para extrair coeficientes com intervalos de confiança
extract_coefs <- function(model, model_name) {
  # Extrair coeficientes
  coefs <- broom.mixed::tidy(model, conf.int = TRUE, effects = "fixed")
  
  # Remover intercepto
  coefs <- coefs[coefs$term != "(Intercept)", ]
  
  # Adicionar nome do modelo
  coefs$model <- model_name
  
  return(coefs)
}

# Extrair coeficientes dos melhores modelos
coefs_CVc <- extract_coefs(mod_globalCVc, "Community variability")
coefs_CVe <- extract_coefs(mod_globalCVe, "Population variability")
coefs_Delta <- extract_coefs(mod_globalDelta, "Dominance effect")
coefs_Psi <- extract_coefs(mod_globalPsi, "Asynchrony effect")
coefs_omega <- extract_coefs(mod_globalomega, "Diversity effect")

# Combinar todos os coeficientes
all_coefs <- bind_rows(coefs_CVc, coefs_CVe, coefs_Delta, coefs_Psi, coefs_omega)

# Padronizar nomes das variáveis para melhor visualização
all_coefs <- all_coefs %>%
  mutate(term_clean = case_when(
    term == "s_inv_rich_z" ~ "Non-native richness",
    term == "s_inv_rel_abund_z" ~ "Non-native abundance",
    term == "s_nat_rich_covar" ~ "Native richness",
    term == "yrs_with_intro_z" ~ "Years since introduction",
    term == "b_spat_wc_mean_z" ~ "Connectivity between basins",
    term == "s_spat_btw_z" ~ "Site betweenness",
    term == "CVTemp" ~ "Thermal variability",
    term == "CVlogQ" ~ "Flow variability",
    TRUE ~ term
  ))


#Updated gabi chart

all_coefs <- all_coefs[c(-38,-4,-12,-20,-28,-36),]

lim_global =
  max(abs(c(all_coefs$estimate,
            all_coefs$conf.low,
            all_coefs$conf.high)),
      na.rm = TRUE) * 1.1


ordem = c("Non-native abundance",
          "Years since introduction",
          "Site betweenness",
          "Native richness",
          "Non-native richness",
          "Thermal variability",
          "Flow variability")


all_coefs = all_coefs |>
  mutate(term_clean = factor(term_clean, levels = rev(
    ordem[ordem %in% unique(term_clean)]
  )))

all_coefs |>
  ggplot(aes(x = estimate, y = term_clean,
             color = term_clean)) +
  
geom_vline(xintercept = 0,
           linetype = "dashed",
           color = "#060606",
           linewidth = 0.9) +
  
  geom_errorbar(aes(xmin = conf.low,
                    xmax = conf.high), width = 0,
                linewidth = 1.4, show.legend = FALSE) +
  
  
  geom_point(size = 3) +
  

  
  facet_wrap(~model,
             ncol = 2, 
             scales = "fixed",
             strip.position = "top") +
  
  
  coord_cartesian(xlim = c(-lim_global, lim_global)) +
  
  
  scale_color_manual(values= c( "#2E86C1", "#7EC8F0", "#E69F00", "#012A45","#034E7B","#009E73", "#1AE4B6FF")) +
  
  
  labs(x = NULL,                            
       y = NULL) +
  
  guides(color = 
           guide_legend(nrow = 2, 
                        byrow = TRUE, 
                        override.aes = list(size = 5, linewidth = 1))) +
  
  theme_minimal(base_size = 24) +
  theme(
    strip.background = element_rect(fill = "white", color = NA),
    strip.text = element_text(face = "bold", size = 20, color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.spacing = unit(1.1, "lines"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = 17, face = "bold"),
    legend.position = "bottom",
    legend.text = element_text(size = 12),
    legend.title = element_blank(),
    plot.margin = margin(14, 20, 14, 14)
  ) 


#Uptaded gtk gabi chart

library(ggplot2)
library(ggh4x) # Novo pacote necessário

lim_global = max(abs(c(all_coefs$estimate,
                       all_coefs$conf.low,
                       all_coefs$conf.high)),
                 na.rm = TRUE) * 1.1

ordem = c("Site betweenness",
          "Flow variability",
          "Thermal variability",
          "Native richness",
          "Non-native richness",
          "Non-native abundance",
          "Years since introduction")

# 2. Organizar o fator do eixo Y E do facet (modelos)
# Criamos um fator para o 'model' para garantir que a letra correta 
# corresponda ao gráfico correto no design!
unique(all_coefs$term_clean)

all_coefs = all_coefs |>
  mutate(
    term_clean = factor(term_clean, levels = ordem[ordem %in% unique(term_clean)]),
    
    # Força a ordem: A=Community, B=Population, C=Diversity, D=Asynchrony, E=Dominance
    model = factor(model, levels = c("Community variability", 
                                     "Population variability", 
                                     "Diversity effect", 
                                     "Asynchrony effect", 
                                     "Dominance effect"))
  )

# 3. Criar o layout retangular (O '#' preenche o espaço vazio)
# O topo tem 2 colunas, então a letra A fica na esquerda e o '#' na direita
design <- "
  AA
  BD
  CE
"

# 4. O Gráfico
graf_estab_amb <- all_coefs |>
  ggplot(aes(x = estimate, y = factor(term_clean),
             color = term_clean)) +
  
  geom_vline(xintercept = 0,
             linetype = "dashed",
             color = "#060606",
             linewidth = 0.9) +
  
  geom_errorbar(aes(xmin = conf.low,
                    xmax = conf.high), width = 0,
                linewidth = 1.8, show.legend = FALSE) +
  
  geom_point(size = 4.9) +
  
  # AQUI: facet_manual no lugar do facet_wrap
  facet_manual(
    vars(model), 
    design = design, 
    strip.position = "top"
  ) +
  
  coord_cartesian(xlim = c(-lim_global, lim_global)) +
  
  scale_color_manual(values= c("#E69F00", "#1AE4B6FF", "#009E73", "#261982","#2E86C1","#7EC8F0", "#cfcbf9")) +
  
  labs(x = NULL,                            
       y = NULL) +
  
  guides(color = 
           guide_legend(nrow = 2, 
                        byrow = TRUE, 
                        override.aes = list(size = 5, linewidth = 1))) +
  
  theme_minimal(base_size = 24) +
  theme(
    strip.background = element_rect(fill = "white", color = NA),
    strip.text = element_text(face = "bold", size = 25, color = "black"),
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    panel.spacing = unit(1.1, "lines"),
    axis.text.y = element_blank(),
    axis.ticks.y = element_blank(),
    axis.text.x = element_text(size = 17, face = "bold"),
    legend.position = "bottom",
    legend.text = element_text(size = 19.5),
    legend.title = element_blank(),
    legend.box.just = "center",
    legend.justification = "center",
    plot.margin = margin(1,1, 1, 1)
  )


# Exibir
graf_estab_amb



ggsave("graf_estab_amb.png",
       plot = graf_estab_amb,
       width = 35, height = 31, units = "cm",
       dpi = 300, bg = "white")
