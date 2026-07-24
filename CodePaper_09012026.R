
setwd("")

NuProfile = read.csv("NuponixProfileDataAnalysis_30072025.csv", header=T)


##############################################################################################################################################
##############################################################################################################################################
###################Libraries ####################################################################################

library(doBy)
library(Hmisc)
library(PerformanceAnalytics)
library(dplyr)
library(ggplot2)
library(tidyr)
library(ggpmisc)
library(lme4)
library(emmeans)




##############################################################################################################################################
##############################################################################################################################################
################### Glance at the data ####################################################################################

head(NuProfile)
summary (NuProfile)
tail(NuProfile)

NuProfile$Block <- as.character(NuProfile$Block)


Treatments = table(NuProfile$Block, NuProfile$GrowMethod)
nrow(NuProfile)


SummaryStatsNuProfile=summaryBy(Chlorophyll_SPAD_22052025 + Height_cm_atHarvest + Width_mm_atHarvest + WetPlantWeight_g_atHarvest + 
                                  DryPlantWeight_g + LengthBiggestBud_cm_Dry +WeightBiggestBud_g_Dry + BuckedWeight_g   
                                ~ GrowMethod + Block, data = NuProfile, 
                                FUN = list(mean, sd), na.rm=T)

SummaryStatsNuProfile[, sapply(SummaryStatsNuProfile, is.numeric)] <- 
  round(SummaryStatsNuProfile[, sapply(SummaryStatsNuProfile, is.numeric)], 2)

SummaryStatsNuProfile

#write.table(SummaryStatsNuProfile, file = "SummaryStatsNuProfile_15012026.txt", sep = "\t", row.names = FALSE)



####Figure 1 ####################################
Correlations = NuProfile %>% select(14:17, 19:22)
#Correlations_numeric <- as.data.frame(sapply(Correlations, as.numeric))
chart.Correlation(Correlations, histogram=TRUE, pch=19)




###Correlations##
MultipleCorrelations <-rcorr(as.matrix(Correlations))

out <- data.frame(
  row = rep(rownames(MultipleCorrelations$r), times = ncol(MultipleCorrelations$r)),
  col = rep(colnames(MultipleCorrelations$r), each = nrow(MultipleCorrelations$r)),
  correlation = as.vector(MultipleCorrelations$r),
  p_value = as.vector(MultipleCorrelations$P)
)

# Write to file
write.table(out, 
            file = "CorrelationsNuProfile_15012026.txt", 
            sep = "\t", 
            quote = FALSE, 
            row.names = FALSE)


#################### PAPER FIGUREs S1-S4  correlations partitioned by treatment Jan 9, 2026 ###################################################
head(NuProfile)
table(NuProfile$Treatment, NuProfile$GrowMethod)



Treatment1RW= subset(NuProfile, Treatment==1)
CorrelationsT1RW = Treatment1RW %>% select(14:17,20,21,22) 
chart.Correlation(CorrelationsT1RW, histogram=TRUE, pch=19)



Treatment2_2L= subset(NuProfile, Treatment==2)
CorrelationsT2_2L = Treatment2_2L %>% select(14:17,20,21,22) 
chart.Correlation(CorrelationsT2_2L, histogram=TRUE, pch=19)



Treatment3_3L= subset(NuProfile, Treatment==3)
CorrelationsT3_3L = Treatment3_3L %>% select(14:17,20,21, 22) 
chart.Correlation(CorrelationsT3_3L, histogram=TRUE, pch=19)



Treatment4CC= subset(NuProfile, Treatment==4)
CorrelationsT4CC = Treatment4CC %>% select(14:17,20,21,22) 
chart.Correlation(CorrelationsT4CC, histogram=TRUE, pch=19)



########################################################################################################
########################################## SPAD ######################################################
########################################################################################################

########################## Figure 2 SPAD height box and whiskers Jan 9, 2026 Jan 9, 2026 ##############


# 1) Identify and order the SPAD columns
SPAD_cols <- names(NuProfile)[grepl("^Chlorophyll_", names(NuProfile))]
SPAD_levels <- SPAD_cols[order(readr::parse_number(SPAD_cols))]

# 2) Long format
long_spad <- NuProfile %>%
  pivot_longer(
    cols = all_of(SPAD_cols),
    names_to = "Time",
    values_to = "SPAD"
  ) %>%
  mutate(Time = factor(Time, levels = SPAD_levels))

# Create a numeric version of Time for regression
long_spad <- long_spad %>%
  mutate(Time_num = as.numeric(Time))

# Calculate regression equations for each GrowMethod
regression_data_spad <- long_spad %>%
  group_by(GrowMethod) %>%
  do({
    mod <- lm(SPAD ~ Time_num, data = .)
    data.frame(
      intercept = coef(mod)[1],
      slope = coef(mod)[2],
      r_squared = summary(mod)$r.squared,
      equation = sprintf("y = %.2f + %.2fx (R² = %.2f)", 
                         coef(mod)[1], coef(mod)[2], summary(mod)$r.squared)
    )
  })

# Create position for equation labels (top-right by default)
equation_positions_spad <- data.frame(
  GrowMethod = unique(long_spad$GrowMethod),
  x = length(unique(long_spad$Time)) - 0.5,
  y = quantile(long_spad$SPAD, probs = 0.95, na.rm = TRUE) - c(0, 3, 6, 9)
)

# Merge equations with positions
equation_labels_spad <- merge(regression_data_spad, equation_positions_spad, by = "GrowMethod")

# Boxplot with regression lines and equations
ggplot(long_spad,
       aes(x = Time, y = SPAD, fill = GrowMethod)) +
  geom_boxplot(
    position = position_dodge(width = 0.8),
    outlier.shape = NA,
    width = 0.6,
    alpha = 0.3
  ) +
  geom_jitter(
    aes(color = GrowMethod),
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
    alpha = 0.7,  # Darker dots (was 0.3)
    size = 1
  ) +
  # Add regression lines
  geom_smooth(
    aes(x = Time_num, y = SPAD, group = GrowMethod, color = GrowMethod),
    method = "lm",
    se = FALSE,
    linetype = "dashed",  # Dotted/dashed lines
    size = 0.8,
    data = long_spad
  ) +
  # Add equation labels
  geom_text(
    data = equation_labels_spad,
    aes(x = x, y = y, label = equation, color = GrowMethod),
    hjust = 1.8,  #  align right left
    vjust = 5,  #  align top bottom
    size = 3,
    show.legend = FALSE,
    inherit.aes = FALSE
  ) +
  scale_fill_manual(values = c(
    "RW" = "#ff7f0e",
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4"
  )) +
  scale_color_manual(values = c(
    "RW" = "#ff7f0e",
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4"
  )) +
  labs(
    x = "Time point",
    y = "Chlorophyll level (SPAD)",
    title = "Chlorophyll (SPAD) distributions by Grow Method across time"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))


########### Stats differences SPAD  ###########

#1st measurement
mixed_chlorophyll_measurement1 <- lmer(Chlorophyll_SPAD_08052025 ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_chlorophyll_measurement1)
anova(mixed_chlorophyll_measurement1)
emmeans(mixed_chlorophyll_measurement1, pairwise ~ GrowMethod, adjust = "tukey")

#RW differs from 2l p = <.0001, RW differs from 3L p = 0.0001, RW differs from CC p = 0.0004

#second measurement
mixed_chlorophyll_measurement2 <- lmer(Chlorophyll_SPAD_15052025 ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_chlorophyll_measurement2)
anova(mixed_chlorophyll_measurement2)
emmeans(mixed_chlorophyll_measurement2, pairwise ~ GrowMethod, adjust = "tukey")
#nothing significant


#######last measurement
mixed_chlorophyll_LastMeasurement <- lmer(Chlorophyll_SPAD_22052025 ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_chlorophyll_LastMeasurement)
anova(mixed_chlorophyll_LastMeasurement)
emmeans(mixed_chlorophyll_LastMeasurement, pairwise ~ GrowMethod, adjust = "tukey")
#nothing significant


########################################################################################################
########################################## HEIGHT ######################################################
########################################################################################################

########################## Figure 3 height box and whiskers Jan 9, 2026 ##############

# 1) Identify and order the height columns
time_cols <- names(NuProfile)[grepl("^Height_", names(NuProfile))]
time_levels <- time_cols[order(readr::parse_number(time_cols))]

# 2) Long format
long <- NuProfile %>%
  pivot_longer(
    cols = all_of(time_cols),
    names_to = "Time",
    values_to = "Height"
  ) %>%
  mutate(Time = factor(Time, levels = time_levels))

# numeric time index (keeps the same time ordering) ---
long2 <- long %>%
  mutate(Time_num = as.numeric(Time))

# For x-axis labels (match breaks + labels perfectly)
x_map <- data.frame(
  Time_num = seq_along(levels(long2$Time)),
  Time = levels(long2$Time)
)

# regressions + equation labels per GrowMethod (no new packages) ---
eq_df <- long2 %>%
  group_by(GrowMethod) %>%
  summarise(
    intercept = coef(lm(Height ~ Time_num))[1],
    slope     = coef(lm(Height ~ Time_num))[2],
    r2        = summary(lm(Height ~ Time_num))$r.squared,
    .groups = "drop"
  ) %>%
  mutate(
    label = paste0(
      "y = ", round(slope, 2), "x + ", round(intercept, 2),
      "\nR² = ", round(r2, 2)
    )
  )

# place labels near the right side; y uses a high quantile to reduce overlap
lab_pos <- long2 %>%
  group_by(GrowMethod) %>%
  summarise(
    x = 1,
    y = quantile(Height, probs = 0.99, na.rm = TRUE),
    .groups = "drop"
  )

eq_df <- eq_df %>% left_join(lab_pos, by = "GrowMethod")

# box and whiskers version with darker dots + regression lines + equations
ggplot(long2,
       aes(x = Time_num, y = Height, fill = GrowMethod)) +
  
  geom_boxplot(
    aes(group = interaction(Time_num, GrowMethod)),  # <-- THIS restores multiple boxes per time
    position = position_dodge(width = 0.8),
    outlier.shape = NA,
    width = 0.6,
    alpha = 0.3
  ) +
  
  geom_jitter(
    aes(color = GrowMethod),
    position = position_jitterdodge(jitter.width = 0.2, dodge.width = 0.8),
    alpha = 0.7,   # <-- make dots darker 
    size = 1
  ) +
  
  # regression lines per GrowMethod
  geom_smooth(
    aes(color = GrowMethod, group = GrowMethod),
    method = "lm",
    se = FALSE,
    linetype = "dotted",
    linewidth = 0.7
  ) +
  
  # equations per GrowMethod, colored
  geom_text(
    data = eq_df,
    aes(x = x, y = y, label = label, color = GrowMethod),
    hjust = 0, vjust = 1, show.legend = FALSE, size = 3,
    inherit.aes = FALSE
  ) +
  
  # show original Time labels
  scale_x_continuous(
    breaks = x_map$Time_num,
    labels = x_map$Time
  ) +
  
  scale_fill_manual(values = c(
    "RW" = "#ff7f0e",  # Orange
    "2L" = "#2ca02c",  # Green
    "3L" = "#800020",  # Burgundy
    "CC" = "#1f77b4"   # Blue
  )) +
  scale_color_manual(values = c(
    "RW" = "#ff7f0e",
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4"
  )) +
  labs(
    x = "Time point",
    y = "Plant height (cm)",
    title = "Plant height distribution by GrowMethod across time"
  ) +
  theme_minimal() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))



##### stats height



# First measurement ############################

mixed_height1 <- lmer(Height_cm_01052025 ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_height1)
anova(mixed_height1)
emmeans(mixed_height1, pairwise ~ GrowMethod, adjust = "tukey")
#nothing significant

# second measurement ############################

mixed_height2 <- lmer(Height_cm_08052025 ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_height2)
anova(mixed_height2)
emmeans(mixed_height2, pairwise ~ GrowMethod, adjust = "tukey")
#2L differs from CC P = 0.0089

# third measurement ############################

mixed_height3 <- lmer(Height_cm_15052025 ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_height3)
anova(mixed_height3)
emmeans(mixed_height3, pairwise ~ GrowMethod, adjust = "tukey")
#nothing significant


##at harvest ############################

mixed_heigh_harvest <- lmer(Height_cm_atHarvest ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_heigh_harvest)
anova(mixed_heigh_harvest)
emmeans(mixed_heigh_harvest, pairwise ~ GrowMethod, adjust = "tukey")
  #RW differs  from 2L  P = 0.0123
  #RW differs  from CC  P = 0.0046
  #RW differs  from 3L  P = 0.0115

#After accounting for block effects, GrowMethod significantly influenced final plant height. 
#Plants grown under RW were approximately 6 cm shorter at harvest compared to 2L, 3L, and CC. 
#No significant differences in height were observed among 2L, 3L, and CC.


########################################################################################################
########################################## WEIGHT ######################################################
########################################################################################################

########################## Figure 4 weight diff panels Jan 9, 2026 ##############



measurement_cols <- c(
  "WetPlantWeight_g_atHarvest",
  "DryPlantWeight_g",
  "WeightBiggestBud_g_Dry",
  "BuckedWeight_g"
)

measurement_labels <- c(
  "Wet plant weight at harvest",
  "Dry plant weight",
  "Biggest Inflorescence dry weight",
  "Bucked weight"
)

df_long_weights <- NuProfile %>%
  pivot_longer(
    cols = all_of(measurement_cols),
    names_to = "Measurement",
    values_to = "Weight"
  ) %>%
  mutate(
    Measurement = factor(
      Measurement,
      levels = measurement_cols,
      labels = measurement_labels
    )
  )

ggplot(df_long_weights,
       aes(x = GrowMethod, y = Weight, fill = GrowMethod)) +   # grow method on x-axis
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6,
    alpha = 0.3
  ) +
  geom_jitter(
    aes(color = GrowMethod),
    position = position_jitter(width = 0.15),
    alpha = 0.7,
    size = 1.8
  ) +
  facet_wrap(~ Measurement, nrow = 2, scales = "free_y") +     # 4 panels
  scale_fill_manual(values = c(
    "RW" = "#ff7f0e",
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4"
  )) +
  scale_color_manual(values = c(
    "RW" = "#ff7f0e",
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4"
  )) +
  labs(
    x = "Grow Method",
    y = "Weight (g)"
  ) +
  theme_minimal() +
  theme(
    strip.text = element_text(size = 12, face = "bold"),   # panel titles
    axis.text.x = element_text(angle = 45, hjust = 1)
  )


##### stats weight at harvest ####

mixed_wet_weight <- lmer(WetPlantWeight_g_atHarvest ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_wet_weight)
anova(mixed_wet_weight)
emmeans(mixed_wet_weight, pairwise ~ GrowMethod, adjust = "tukey")
#2L - CC    P= 0.0360
#CC - RW    P = 0.0476

summaryBy(WetPlantWeight_g_atHarvest ~ GrowMethod, data = NuProfile, Fun = mean, na.rm=T)


mixed_dry_weight <- lmer(DryPlantWeight_g ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_dry_weight)
anova(mixed_dry_weight)
emmeans(mixed_dry_weight, pairwise ~ GrowMethod, adjust = "tukey")
#2L - CC    P= 0.0183


mixed_dry_bud_weight <- lmer(WeightBiggestBud_g_Dry ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_dry_bud_weight)
anova(mixed_dry_bud_weight)
emmeans(mixed_dry_bud_weight, pairwise ~ GrowMethod, adjust = "tukey")
#2L - RW    P= 0.0102


mixed_Buckedweight <- lmer(BuckedWeight_g ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_Buckedweight)
anova(mixed_Buckedweight)
emmeans(mixed_Buckedweight, pairwise ~ GrowMethod, adjust = "tukey")
#2L - CC P=0.0241

summaryBy(BuckedWeight_g ~GrowMethod, data = NuProfile, FUN = mean, na.rm=T)



###################### Percent lost in water etc.  #####
PercentDryToWetWeight = (NuProfile$DryPlantWeight_g / NuProfile$WetPlantWeight_g_atHarvest) * 100
AVGDryToWet=mean(PercentDryToWetWeight, na.rm=T)# 34.90 is percent that remains, so approx 65 prcent is lost in water
sort(PercentDryToWetWeight)



PercentBuckedToDryWeight = (NuProfile$BuckedWeight_g / NuProfile$DryPlantWeight_g) * 100
AVGBuckedToDry=mean(PercentBuckedToDryWeight, na.rm=T)# 68.51059 is percent that remains, so approx 31 prcent is lost in stems and twigs
sort(PercentBuckedToDryWeight)


PercentColaDryWeight = (NuProfile$WeightBiggestBud_g_Dry / NuProfile$DryPlantWeight_g) * 100
mean(PercentColaDryWeight, na.rm=T)# 2.026917 is percent of the cola to the dry weight 
sort(PercentColaDryWeight)






########################################################################################################
########################################## Microbial ######################################################
########################################################################################################

########################## Figure 7 Microbial one panel  height box and whiskers Jan 9, 2026 Jan 9, 2026 ##############



# Box and whiskers grouped by GrowMethod (all blocks combined)

MicrobesGraph_Box_GrowMethod <- ggplot(
  NuProfile,
  aes(x = GrowMethod,
      y = MicrobialGrowth_atHarvest,
      fill = GrowMethod)
) +
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6,
    alpha = 0.3
  ) +
  geom_jitter(
    aes(color = GrowMethod),
    position = position_jitter(width = 0.15),
    alpha = 0.7,
    size = 1.8
  ) +
  scale_fill_manual(values = c(
    "RW" = "#ff7f0e",
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4"
  )) +
  scale_color_manual(values = c(
    "RW" = "#ff7f0e",
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4"
  )) +
  labs(
    x = "Grow Method",
    y = "Microbial Growth at Harvest",
    title = "Distribution of Microbial Growth by Grow Method"
  ) +
  theme_bw() +
  theme(
    axis.text      = element_text(size = 14),
    axis.title     = element_text(size = 16, face = "bold"),
    plot.title     = element_text(size = 18, face = "bold"),
    axis.text.x    = element_text(face = "bold", size = 12,
                                  angle = 45, hjust = 1)
  )

MicrobesGraph_Box_GrowMethod


######################## stats microbes at harvest #################
mixed_Microbes <- lmer(MicrobialGrowth_atHarvest ~ GrowMethod + (1|Block), data = NuProfile)
summary(mixed_Microbes)
anova(mixed_Microbes)
emmeans(mixed_Microbes, pairwise ~ GrowMethod, adjust = "tukey")

#A linear mixed-effects model revealed a strong effect of GrowMethod on microbial growth at harvest (F = 82.6). 
#Microbial growth was significantly higher under RW compared to 2L, 3L, and CC (Tukey-adjusted p < 0.0001 for all comparisons). 
#No significant differences were detected among 2L, 3L, and CC. Block effects accounted for minimal variance, 
#indicating that treatment effects were consistent across blocks.

#contrast estimate    SE   df t.ratio p.value
#2L - 3L   0.24046 0.147 79.8   1.632  0.3669
#2L - CC   0.24583 0.150 79.2   1.640  0.3624
#2L - RW  -1.66264 0.145 79.6 -11.431  <.0001
#3L - CC   0.00537 0.149 79.5   0.036  1.0000
#3L - RW  -1.90310 0.143 79.0 -13.318  <.0001
#CC - RW  -1.90847 0.147 79.3 -12.992  <.0001

mean(mixed_Microbes)

NuProfile %>%
  group_by(GrowMethod) %>%
  summarise(
    Mean = mean(MicrobialGrowth_atHarvest, na.rm = TRUE),
    SD = sd(MicrobialGrowth_atHarvest, na.rm = TRUE),
    n = n(),
    .groups = "drop"
  )


##################################################################################################################  
################### Means data ######################################################### 
################################################################################################################## 

NuProfileMeans = read.csv("SummaryStatsNuProfileAll_Clean17032026.csv", header=T)
NuProfileMeans$Block <- as.character(NuProfileMeans$Block)

head(NuProfileMeans)



################# Table ########

CannabsTerpsMean=summaryBy(CBGA + THC + CBC + THCTot + MYRCENE + BORNEOL2 + CARYOPHYLLENE + HUMULENE + 
            VALENCENE + BISABOLOL ~ GrowMethod, data = NuProfileMeans, Fun = mean)


write.csv(CannabsTerpsMean, file = "MeanCannabsTerps.csv")

######################### Cannabs Terps Heavy Metals 4 panels fig Jan 9 2026 #########

# color palette
mycols <- c(
  "2L" = "#2ca02c",
  "3L" = "#800020",
  "CC" = "#1f77b4",
  "RW" = "#ff7f0e"
)

# 1) Long format for compounds
df_long_cann <- NuProfileMeans %>%
  pivot_longer(
    cols = c(THCTot, TotCannnabs, TotalTerps, TotalHeavyMetals),
    names_to = "Compound",
    values_to = "Concentration"
  ) %>%
  mutate(
    Compound = factor(
      Compound,
      levels = c("THCTot", "TotCannnabs", "TotalTerps", "TotalHeavyMetals"),
      labels = c(
        "Total THC",
        "Total Cannabinoids",
        "Total Terpenes",
        "Heavy Metals"
      )
    ),
    GrowMethod = factor(GrowMethod, levels = c("2L", "3L", "CC", "RW"))
  )

# 2) Plot
ggplot(
  df_long_cann,
  aes(x = GrowMethod, y = Concentration, fill = GrowMethod)
) +
  
  # boxplots
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6,
    alpha = 0.3
  ) +
  
  # jittered individual points
  geom_jitter(
    aes(color = GrowMethod),
    position = position_jitter(width = 0.15),
    alpha = 0.7,
    size = 1.8
  ) +
  
  # one panel per compound
  facet_wrap(~ Compound, nrow = 2, scales = "free_y") +
  
  # colors
  scale_fill_manual(values = mycols, drop = FALSE) +
  scale_color_manual(values = mycols, drop = FALSE) +
  
  # labels
  labs(
    x = "Grow Method",
    y = "Concentration",
    title = "Cannabinoids, Terpenes, and Heavy Metals by Grow Method"
  ) +
  
  # theme 
  theme_minimal() +
  theme(
    strip.text   = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(angle = 45, hjust = 1),
    axis.title   = element_text(size = 14),
    plot.title   = element_text(size = 16, face = "bold"),
    legend.position = "none"
  )




############## Figure S5 ################


df_long_cann <- NuProfileMeans %>%
  pivot_longer(
    cols = c(CBGA, CBC, MYRCENE, BORNEOL2, CARYOPHYLLENE, HUMULENE, VALENCENE, BISABOLOL),
    names_to = "Compound",
    values_to = "Concentration"
  ) %>%
  mutate(
    Compound = factor(
      Compound,
      levels = c("CBGA", "CBC", "MYRCENE", "BORNEOL2", "CARYOPHYLLENE", "HUMULENE", "VALENCENE", "BISABOLOL"),
      labels = c("CBGA", "CBC", "Myrcene", "Borneol", "Caryophyllene", "Humulene", "Valencene", "Bisabolol")
    ),
    GrowMethod = factor(GrowMethod, levels = c("2L", "3L", "CC", "RW"))
  )

# 2) Plot
ggplot(
  df_long_cann,
  aes(x = GrowMethod, y = Concentration, fill = GrowMethod)
) +
  
  # boxplots
  geom_boxplot(
    outlier.shape = NA,
    width = 0.6,
    alpha = 0.3
  ) +
  
  # jittered individual points
  geom_jitter(
    aes(color = GrowMethod),
    position = position_jitter(width = 0.15),
    alpha = 0.7,
    size = 1.8
  ) +
  
  # one panel per compound
  facet_wrap(~ Compound, nrow = 2, scales = "free_y") +
  
  # colors
  scale_fill_manual(values = mycols, drop = FALSE) +
  scale_color_manual(values = mycols, drop = FALSE) +
  
  # labels
  labs(
    x = "Grow Method",
    y = "Concentration",
    title = "Cannabinoids, and Terpenes by Grow Method"
  ) +
  
  # theme 
  theme_minimal() +
  theme(
    strip.text   = element_text(size = 12, face = "bold"),
    axis.text.x  = element_text(angle = 45, hjust = 1),
    axis.title   = element_text(size = 14),
    plot.title   = element_text(size = 16, face = "bold"),
    legend.position = "none"
  )



# CBGA
mixed_CBGA <- lmer(CBGA ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_CBGA)
anova(mixed_CBGA)
emmeans(mixed_CBGA, pairwise ~ GrowMethod, adjust = "tukey")

# CBC
mixed_CBC <- lmer(CBC ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_CBC)
anova(mixed_CBC)
emmeans(mixed_CBC, pairwise ~ GrowMethod, adjust = "tukey")

# Myrcene
mixed_MYRCENE <- lmer(MYRCENE ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_MYRCENE)
anova(mixed_MYRCENE)
emmeans(mixed_MYRCENE, pairwise ~ GrowMethod, adjust = "tukey")

# Borneol
mixed_BORNEOL <- lmer(BORNEOL2 ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_BORNEOL)
anova(mixed_BORNEOL)
emmeans(mixed_BORNEOL, pairwise ~ GrowMethod, adjust = "tukey")

# Caryophyllene
mixed_CARYOPHYLLENE <- lmer(CARYOPHYLLENE ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_CARYOPHYLLENE)
anova(mixed_CARYOPHYLLENE)
emmeans(mixed_CARYOPHYLLENE, pairwise ~ GrowMethod, adjust = "tukey")

# Humulene
mixed_HUMULENE <- lmer(HUMULENE ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_HUMULENE)
anova(mixed_HUMULENE)
emmeans(mixed_HUMULENE, pairwise ~ GrowMethod, adjust = "tukey")

# Valencene
mixed_VALENCENE <- lmer(VALENCENE ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_VALENCENE)
anova(mixed_VALENCENE)
emmeans(mixed_VALENCENE, pairwise ~ GrowMethod, adjust = "tukey")

# Bisabolol
mixed_BISABOLOL <- lmer(BISABOLOL ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_BISABOLOL)
anova(mixed_BISABOLOL)
emmeans(mixed_BISABOLOL, pairwise ~ GrowMethod, adjust = "tukey")







### Stats on cannabs terps heavy metals###
mixed_THC <- lmer(THCTot ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_THC)
anova(mixed_THC)
emmeans(mixed_THC, pairwise ~ GrowMethod, adjust = "tukey")

#2L - 3L   p =  0.0629
#2L - CC    p =   0.9998
#2L - RW    p =   0.0859
#3L - CC    p =   0.0552
#3L - RW   p =   0.0013
#CC - RW    p =  0.0977


mixed_TotCannnabs <- lmer(TotCannnabs ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_TotCannnabs)
anova(mixed_TotCannnabs)
emmeans(mixed_TotCannnabs, pairwise ~ GrowMethod, adjust = "tukey")

# 2L - 3L    -1.635 0.586 Inf  -2.790  0.0270
# 2L - CC     0.117 0.586 Inf   0.201  0.9971
# 2L - RW     1.650 0.586 Inf   2.816  0.0251
# 3L - CC     1.752 0.586 Inf   2.991  0.0148
# 3L - RW     3.285 0.586 Inf   5.606 <0.0001
# CC - RW     1.532 0.586 Inf   2.615  0.0442


mixed_TotalTerps <- lmer(TotalTerps ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_TotalTerps)
anova(mixed_TotalTerps)
emmeans(mixed_TotalTerps, pairwise ~ GrowMethod, adjust = "tukey")
# 2L - 3L   0.05000 0.0664 Inf   0.753  0.8752
# 2L - CC   0.05200 0.0664 Inf   0.784  0.8620
# 2L - RW  -0.00975 0.0664 Inf  -0.147  0.9989
# 3L - CC   0.00200 0.0664 Inf   0.030  1.0000
# 3L - RW  -0.05975 0.0664 Inf  -0.900  0.8046
# CC - RW  -0.06175 0.0664 Inf  -0.930  0.7885



mixed_HeavyMetals <- lmer(TotalHeavyMetals ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_HeavyMetals)
anova(mixed_HeavyMetals)
emmeans(mixed_HeavyMetals, pairwise ~ GrowMethod, adjust = "tukey")
#3L - RW    -5.632 2.3 Inf  -2.446  0.0687








######################################## Paper Figure S6 ######################################## 
# 1)  variables 
vars <- NuProfileMeans %>%
  select(15,17,19, 28:33) #28:33-> terps, 35:42-> unknowns

vars_num <- vars %>% select(where(is.numeric))
meta <- NuProfileMeans %>% select(GrowMethod, Block)

# 2) Remove rows with NAs 
complete_idx <- complete.cases(vars_num)
vars_num <- vars_num[complete_idx, ]
meta <- meta[complete_idx, ]

# 3) Run PCA
pca_fit <- prcomp(vars_num, center = TRUE, scale. = TRUE)

# 4) Build scores dataframe with aligned metadata
scores <- bind_cols(meta, as.data.frame(pca_fit$x))

# 5) Percent variance for axis labels
var_expl <- (pca_fit$sdev^2) / sum(pca_fit$sdev^2)
pc1_lab <- paste0("PC1 (", round(100 * var_expl[1], 1), "%)")
pc2_lab <- paste0("PC2 (", round(100 * var_expl[2], 1), "%)")

# 6) Get loadings (variable contributions)
loadings <- as.data.frame(pca_fit$rotation[, 1:2])
loadings$variable <- rownames(loadings)
rownames(loadings) <- NULL

# Scale loadings 
scale_factor <- 0.8
loadings[, c("PC1", "PC2")] <- loadings[, c("PC1", "PC2")] * scale_factor

# 7) PCA plot 
pca_plot <- ggplot(scores, aes(x = PC1, y = PC2)) +
  
  # filled 95% confidence ellipses
  stat_ellipse(
    aes(fill = GrowMethod),
    geom  = "polygon",
    level = 0.95,
    type  = "t",
    alpha = 0.18,
    color = NA      # <-- removes the dark outline
  ) +
  
  # sample points
  geom_point(
    aes(color = GrowMethod),
    size = 3,
    alpha = 0.9,
    shape = 16
  ) +
  
  scale_color_manual(values = c(
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4",
    "RW" = "#ff7f0e"
  )) +
  scale_fill_manual(values = c(
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4",
    "RW" = "#ff7f0e"
  )) +
  
  labs(
    title = "PCA of lab testing results",
    x = pc1_lab,
    y = pc2_lab,
    color = "GrowMethod",
    fill  = "GrowMethod"
  ) +
  theme_minimal(base_size = 14)

# print the plot
print(pca_plot)


# loadings data 
loadings_data <- loadings %>%
  select(variable, PC1, PC2, PC3, Pce) %>%
  rename(Loading_PC1 = PC1, Loading_PC2 = PC2)

#  loadings
print(loadings_data)
loadings2 <- as.data.frame(pca_fit$rotation[, 1:4])



# Variance explained
var_expl <- (pca_fit$sdev^2) / sum(pca_fit$sdev^2)

cat("\n=== Variance Explained (%) ===\n")
print(round(100 * var_expl[1:5], 2))

# Loadings (variable contributions)
loadings <- as.data.frame(pca_fit$rotation)
loadings$Variable <- rownames(loadings)

cat("\n=== Top Drivers of PC1 ===\n")
print(loadings[order(abs(loadings$PC1), decreasing = TRUE), c("Variable","PC1")][1:10, ])

cat("\n=== Top Drivers of PC2 ===\n")
print(loadings[order(abs(loadings$PC2), decreasing = TRUE), c("Variable","PC2")][1:10, ])

# Correlations between original variables and PCs
correlations <- cor(vars_num, pca_fit$x)

cat("\n=== Strongest Positive Correlations with PC1 ===\n")
print(sort(correlations[,1], decreasing = TRUE)[1:8])

cat("\n=== Strongest Negative Correlations with PC1 ===\n")
print(sort(correlations[,1])[1:8])

cat("\n=== Strongest Positive Correlations with PC2 ===\n")
print(sort(correlations[,2], decreasing = TRUE)[1:8])

cat("\n=== Strongest Negative Correlations with PC2 ===\n")
print(sort(correlations[,2])[1:8])

# Group separation tests
cat("\n=== ANOVA: PC1 by GrowMethod ===\n")
print(summary(aov(PC1 ~ GrowMethod, data = scores)))

cat("\n=== ANOVA: PC2 by GrowMethod ===\n")
print(summary(aov(PC2 ~ GrowMethod, data = scores)))






############# Stats Linear model on PC1, ############# 
anova_pc1 <- aov(PC1 ~ Block + GrowMethod, data = scores)
summary(anova_pc1)

mixed_pc1 <- lmer(PC1 ~ GrowMethod + (1|Block), data = scores)
summary(mixed_pc1)
anova(mixed_pc1)


###########################################################################################
##################Weight THC over wet and dry and bud #########################################################################
###########################################################################################


#################How much THC per plant? #####################################

THCOnBucked=NuProfileMeans$THC_mg_g * NuProfileMeans$BuckedWeight_g.mean
PerPlantTHCEstimate=THCOnBucked/1000 
sort(PerPlantTHCEstimate)
mean(PerPlantTHCEstimate, na.rm=T)

summaryBy(PerPlantTHCEstimate ~ GrowMethod, data = NuProfileMeans, FUN = mean)
summaryBy(TotCannnabs ~ GrowMethod, data = NuProfileMeans, FUN = mean)

NuProfileMeans <- NuProfileMeans %>%
  mutate(
    THCOnBucked = THC_mg_g * BuckedWeight_g.mean,
    PerPlantTHCEstimate = THCOnBucked / 1000
  )


mixed_THCPerPlant <- lmer(PerPlantTHCEstimate ~ GrowMethod + (1|Block), data = NuProfileMeans)
summary(mixed_THCPerPlant)
anova(mixed_THCPerPlant)
emmeans(mixed_THCPerPlant, pairwise ~ GrowMethod, adjust = "tukey")
# 2L - 3L   -3.7529 1.2  9  -3.139  0.0487
# 2L - CC   -3.4503 1.2  9  -2.886  0.0713
# 2L - RW   -0.0409 1.2  9  -0.034  1.0000
# 3L - CC    0.3027 1.2  9   0.253  0.9939
# 3L - RW    3.7121 1.2  9   3.105  0.0513
# CC - RW    3.4094 1.2  9   2.852  0.0750


ggplot(NuProfileMeans,
       aes(x = GrowMethod, y = PerPlantTHCEstimate, fill = GrowMethod)) +
  geom_boxplot(outlier.shape = NA, width = 0.6, alpha = 0.3) +
  geom_jitter(aes(color = GrowMethod),
              width = 0.15, alpha = 0.7, size = 2) +
  scale_fill_manual(values = mycols, drop = FALSE) +
  scale_color_manual(values = mycols, drop = FALSE) +
  scale_y_continuous(
    limits = c(0, NA),                 # start at 0, auto upper limit
    expand = expansion(mult = c(0, 0.2)) # no space below, extra space above
  ) +
  labs(
    x = "Grow Method",
    y = "Estimated THC per plant (g)",
    title = "THC Yield"
  ) +
  theme_bw() +
  theme(axis.text.x = element_text(angle = 45, hjust = 1))






####################### PCA All Figure 8#######################################

#########################estimates Jan 10 2025


#medianMicrobial = NuProfile %>%
#  group_by(Block,GrowMethod) %>%
#  summarise(
#    median_microbial = median(MicrobialGrowth_atHarvest, na.rm = TRUE),
#    .groups = "drop"
#  )
#write.table(medianMicrobial, file = "medianMicrobial_Jan102026.txt", sep = "\t", row.names = FALSE)


# 1) Select variables and numeric columns
vars_all <- NuProfileMeans %>%
  select(4:11, 15, 17, 19, 22:33) #28:33-> terps, 35:42-> unknowns

vars_all_num <- vars_all %>% select(where(is.numeric))
meta_all <- NuProfileMeans %>% select(GrowMethod, Block)

# 2) Remove rows with NAs from both vars_all_num and meta_all
complete_idx_all <- complete.cases(vars_all_num)
vars_all_num <- vars_all_num[complete_idx_all, ]
meta_all <- meta_all[complete_idx_all, ]

# 3) Run PCA
pca_all_fit <- prcomp(vars_all_num, center = TRUE, scale. = TRUE)

# 4) Build scores dataframe with aligned metadata
scores_all <- bind_cols(meta_all, as.data.frame(pca_all_fit$x))

# 5) Percent variance for axis labels
var_expl_all <- (pca_all_fit$sdev^2) / sum(pca_all_fit$sdev^2)
pc1_all_lab <- paste0("PC1 (", round(100 * var_expl_all[1], 1), "%)")
pc2_all_lab <- paste0("PC2 (", round(100 * var_expl_all[2], 1), "%)")

# 6) Get loadings (variable contributions)
loadings_all <- as.data.frame(pca_all_fit$rotation[, 1:2])
loadings_all$variable <- rownames(loadings_all)
rownames(loadings_all) <- NULL

# Scale loadings for better visualization
scale_factor <- 0.8
loadings_all[, c("PC1", "PC2")] <- loadings_all[, c("PC1", "PC2")] * scale_factor

# 7) PCA plot with sample points (single dot type)
pca_all_plot <- ggplot(scores_all, aes(x = PC1, y = PC2)) +
  
  # filled 95% confidence ellipses
  stat_ellipse(
    aes(fill = GrowMethod),
    geom  = "polygon",
    level = 0.95,
    type  = "t",
    alpha = 0.18,
    color = NA
  ) +
  
  # sample points
  geom_point(
    aes(color = GrowMethod),
    size = 3,
    alpha = 0.9,
    shape = 16
  ) +
  
  scale_color_manual(values = c(
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4",
    "RW" = "#ff7f0e"
  )) +
  scale_fill_manual(values = c(
    "2L" = "#2ca02c",
    "3L" = "#800020",
    "CC" = "#1f77b4",
    "RW" = "#ff7f0e"
  )) +
  
  labs(
    title = "PCA of All Measurements",
    x = pc1_all_lab,
    y = pc2_all_lab,
    color = "GrowMethod",
    fill  = "GrowMethod"
  ) +
  theme_minimal(base_size = 14)

# Print the plot
print(pca_all_plot)

# Save loadings for reference
loadings_all_data <- loadings_all %>%
  select(variable, PC1, PC2) %>%
  rename(Loading_PC1 = PC1, Loading_PC2 = PC2)

# View loadings
print(loadings_all_data)

# View scores
head(scores_all)
#write.table(scores_all, file = "scores_allPCA_02022026.txt", sep = "\t", row.names = FALSE)
#write.table(loadings_all_data, file = "PCA_all_loadings_02022026.txt", sep = "\t", row.names = F)



