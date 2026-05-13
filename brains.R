# PGLS analysis pipeline
# Assemble traits, match species to the fish phylogeny, compute size-corrected
# residuals, fit candidate PGLS models, and export figures and tables.

# Packages
suppressPackageStartupMessages({
  library(tidyverse)
  library(ape)
  library(nlme)
  library(MuMIn)
  library(ggthemes)
  library(rfishbase)
  library(fishtree)
  library(readxl)
  library(emmeans)
  library(ggbeeswarm)
  library(nationalparkcolors)
  library(adephylo)
  library(cowplot)
  library(xtable)
  library(kableExtra)
  library(ggpubr)
  library(cowplot)
})

# General helper functions
# Format species names, handle missing maxima, fit PGLS models, summarize model
# support, and map unmatched taxa to phylogenetic proxy tips.

# Convert tree labels to "Genus species".
to_binomial <- function(x) {
  gsub("^([^_]+)_([^_]+).*", "\\1 \\2", x)
}

# Return the maximum finite value, or NA if none is available.
safe_max <- function(x) {
  x <- suppressWarnings(as.numeric(x))
  x <- x[is.finite(x)]
  if (length(x) == 0) return(NA_real_)
  max(x)
}

# Fit a PGLS model with an estimated Pagel's lambda correlation structure.
fit_pgls <- function(formula, data, phy,meth="ML") {
  d <- data
  rownames(d) <- d$Species
  
  gls(
    model = formula,
    data = d,
    method = meth,
    correlation = corPagel(
      value = 0.5,
      phy = phy,
      fixed = FALSE,
      form = ~ Species
    )
  )
}

# Summarize model fit, AIC support, and estimated phylogenetic signal.
make_modtab <- function(fits) {
  purrr::imap_dfr(fits, function(fit, nm) {
    tibble(
      model   = nm,
      formula = paste(deparse(formula(fit)), collapse = " "),
      n       = nobs(fit),
      df      = attr(logLik(fit), "df"),
      logLik  = as.numeric(logLik(fit)),
      AIC     = AIC(fit),
      lambda  = coef(fit$modelStruct$corStruct, unconstrained = FALSE)
    )
  }) %>%
    arrange(AIC) %>%
    mutate(
      deltaAIC = AIC - min(AIC),
      weight   = exp(-0.5 * deltaAIC) / sum(exp(-0.5 * deltaAIC))
    )
}

# Identify proxy tips for species absent from the primary fishtree phylogeny.
get_closest <- function(tree,
                        tree_c,
                        tip,
                        all_sp,
                        dat_species,
                        plot_ = FALSE,
                        excl = setdiff(dat_species, tip)) {
  
  tip <- setNames(tip, tip)
  
  tree   <- drop.tip(tree,   intersect(excl, tree$tip.label))
  tree_c <- drop.tip(tree_c, intersect(excl, tree_c$tip.label))
  
  nit <- which(!tip %in% tree_c$tip.label)
  nit_add <- NULL
  
  if (length(nit) > 0) {
    nit_genus <- gsub("(.*) .*", "\\1", tip[nit])
    nit_add <- sapply(
      nit_genus,
      function(x) tree_c$tip.label[grepl(paste0("^", x, " "), tree_c$tip.label)],
      simplify = FALSE
    ) %>%
      unlist() %>%
      unique() %>%
      setdiff(excl)
    
    tree_comb <- keep.tip(tree_c, unique(c(tree$tip.label, tip[-nit], nit_add)))
  } else {
    tree_comb <- keep.tip(tree_c, unique(c(tree$tip.label, tip)))
  }
  
  nn_l <- list()
  
  for (i in tip) {
    tax <- all_sp %>% filter(Species == i)
    
    if (nrow(tax) == 0) {
      nn_l[[i]] <- "Not in tree"
      next
    }
    
    tax_l <- list(
      order  = all_sp %>% filter(Order  == tax$Order[1])  %>% pull(Species),
      family = all_sp %>% filter(Family == tax$Family[1]) %>% pull(Species),
      genus  = all_sp %>% filter(grepl(paste0("^", gsub("(\\w*) .*", "\\1", i), " "), Species)) %>% pull(Species)
    )
    
    i_ <- i
    ord_s <- intersect(tax_l$genus, tree_comb$tip.label)
    
    if (!(i %in% ord_s) && length(ord_s) > 0) {
      i_ <- sample(ord_s, 1)
    }
    
    if (length(ord_s) <= 1) {
      ord_s <- intersect(tax_l$family, tree_comb$tip.label)
      if (!(i %in% ord_s) && length(ord_s) > 0) {
        i_ <- sample(ord_s, 1)
      }
    }
    
    if (length(ord_s) <= 1) {
      ord_s <- intersect(tax_l$order, tree_comb$tip.label)
      if (!(i %in% ord_s) && length(ord_s) > 0) {
        i_ <- sample(ord_s, 1)
      }
    }
    
    if (length(ord_s) <= 1 || !(i_ %in% ord_s)) {
      nn_l[[i]] <- "Not in tree"
      next
    }
    
    
    tree_sub <- keep.tip(tree_comb, ord_s)
    D <- ape::cophenetic.phylo(tree_sub)
    
    candidates <- setdiff(colnames(D), i_)
    nn <- candidates[which.min(D[i_, candidates])]
    
    if (plot_) {
      plot(extract.clade(tree_sub, getMRCA(tree_sub, c(i_, nn))), cex = 0.5)
    }
    
    nn_l[[i]] <- nn
  }
  
  setNames(unlist(nn_l), names(tip))
}

# Load phylogenies
# Load the primary and complete fishtree phylogenies and standardize tip labels.
phy <- fishtree::fishtree_phylogeny()
phy$tip.label <- to_binomial(phy$tip.label)
phy <- drop.tip(phy, which(duplicated(phy$tip.label)))

phy_c <- fishtree::fishtree_complete_phylogeny()[[1]]
phy_c$tip.label <- to_binomial(phy_c$tip.label)
phy_c <- drop.tip(phy_c, which(duplicated(phy_c$tip.label)))


# Harmonize a known synonym.
phy_c$tip.label[grepl("Amioides grossidens", phy_c$tip.label)] <- "Amioides polyacanthus"

# Assemble trait data
# Compile brain mass, body mass, and fecundity data from FishBase and published datasets.
if (T) {
  
  all_sp <- readRDS("data/all_sp.RDS")
  
  # FishBase fecundity and body mass.
  fec_fb <- rfishbase::fecundity()
  
  fb_fec <- fec_fb %>%
    transmute(
      SpecCode,
      WeightMin, WeightMean, WeightMax,
      FecundityMin, FecundityMean, FecundityMax
    ) %>%
    group_by(SpecCode) %>%
    summarise(
      body_mass = safe_max(c(WeightMin, WeightMean, WeightMax)),
      fec       = safe_max(c(FecundityMin, FecundityMean, FecundityMax)),
      .groups = "drop"
    ) %>%
    left_join(all_sp %>% select(Species, SpecCode), by = "SpecCode") %>%
    filter(is.finite(fec)) %>%
    select(Species, body_mass, fec)
  
  # Pecuchet fecundity data.
  pec_fec <- read.csv("data/pecuchet.csv") %>%
    mutate(Species = as.character(Species)) %>%
    group_by(Species) %>%
    summarise(
      fec = safe_max(c(Fecundity.min, Fecundity.mean, Fecundity.max)),
      .groups = "drop"
    )
  
  # Hadj-Hammou fecundity and body mass data.
  had_fec <- readRDS("data/HadjHammou_fecundity.rds") %>%
    transmute(
      Species   = as.character(species),
      fec       = as.numeric(fecundity_eggs_per_female),
      body_mass = as.numeric(mass_g)
    ) %>%
    group_by(Species) %>%
    summarise(
      fec       = safe_max(fec),
      body_mass = safe_max(body_mass),
      .groups = "drop"
    )
  
  # Tsuboi brain and body mass data.
  tsu_brains <- read.csv("data/Tsuboi_teleost.csv") %>%
    mutate(Species = paste(Genus, Species)) %>%
    group_by(Species) %>%
    summarise(
      body_mass  = safe_max(BodyWeight),
      brain_mass = BrainWeight[which.max(BodyWeight)],
      source     = "Tsuboi",
      .groups = "drop"
    )
  
  # Iglesias brain and body mass data.
  ig_brains <- readr::read_csv("data/Iglesias_etal_data.csv", show_col_types = FALSE) %>%
    mutate(
      Species    = paste(Genus, species),
      body_mass  = `Body.Mass(g)`,
      brain_mass = `Brain.Mass(g)`,
      source     = "Iglesias"
    ) %>%
    select(Species, body_mass, brain_mass, source)
  
  # Combine brain and body mass records to one row per species.
  brain_dat <- bind_rows(tsu_brains, ig_brains) %>%
    group_by(Species) %>%
    summarise(
      body_mass  = body_mass[which.max(body_mass)],
      brain_mass = brain_mass[which.max(body_mass)],
      .groups = "drop"
    )
  
  fec_dat <- fb_fec %>%
    bind_rows(had_fec, pec_fec, brain_dat %>% select(Species, body_mass)) %>%
    arrange(Species) %>%
    group_by(Species) %>%
    summarise(
      body_mass = safe_max(body_mass),
      fec       = safe_max(fec),
      .groups = "drop"
    ) %>%
    filter(is.finite(body_mass), is.finite(fec))
  
  sp_int <- intersect(brain_dat$Species, fec_dat$Species)
  
  dat <- brain_dat %>%
    filter(Species %in% sp_int) %>%
    left_join(fec_dat %>% filter(Species %in% sp_int), by = "Species") %>%
    mutate(body_mass = pmax(body_mass.x, body_mass.y, na.rm = TRUE)) %>%
    select(Species, body_mass, brain_mass, fec) %>%
    mutate(
      l_body  = log10(body_mass),
      l_brain = log10(brain_mass),
      l_fec   = log10(fec)
    )
  
  saveRDS(dat, "data/brain_data.RDS")
  
  # Match tree and trait data.
  # Replace missing taxa with proxy tips where possible, then prune the tree and data.
  dat <- readRDS("data/brain_data.RDS")
  
  not_in_tree <- setdiff(dat$Species, phy$tip.label)
  
  if (length(not_in_tree) > 0) {
    closest <- get_closest(
      tree = phy,
      tree_c = phy_c,
      tip = not_in_tree,
      all_sp = all_sp,
      dat_species = dat$Species
    )
    
    closest <- closest[closest != "Not in tree"]
    
    if (length(closest) > 0) {
      closest_n <- sapply(closest, function(x) which(phy$tip.label == x))
      phy$tip.label[closest_n] <- names(closest)
    }
  }
  
  tibble(Species=not_in_tree,proxy=closest) %>% 
    left_join(all_sp) %>% 
    select(Species,proxy,Order,Family) %>% 
    write_csv("data/proxies.csv")
  
  sp   <- intersect(dat$Species, phy$tip.label)
  phy2 <- keep.tip(phy, sp)
  dat  <- dat %>% filter(Species %in% sp)
  
  saveRDS(list(dat = dat, phy = phy2), "data/brain_data_and_tree.RDS")
}

d <- readRDS("data/brain_data_and_tree.RDS")
dat <- d$dat
phy2 <- d$phy

# Size-correct brain mass and fecundity
# Use PGLS residuals from body-mass allometries as relative brain size and relative fecundity.
fit_brain <- gls(
  l_brain ~ l_body,
  data = dat,
  correlation = corPagel(value = 0.5, phy = phy2, fixed = FALSE, form = ~ Species),
  method = "REML"
)


fit_fec <- gls(
  l_fec ~ l_body,
  data = dat,
  correlation = corPagel(value = 0.5, phy = phy2, fixed = FALSE, form = ~ Species),
  method = "REML"
)

dat <- dat %>%
  mutate(
    fec_res   = residuals(fit_fec),
    brain_res = residuals(fit_brain)
  )

# Add habitat and temperature data
# Join habitat classifications and species-level temperature summaries to the trait dataset.
all_hab  <- read_csv("data/all_habitat.csv", show_col_types = FALSE)

hab_tab <- tibble(
  new_hab = as.factor(
    c("marine_notdeep", "reef", "marine_deep", "fresh")),
  hab = c("Marine Shallow", "Reef", "Marine Deep", "Fresh")
)

hab   <- all_hab %>% filter(Species %in% dat$Species) %>% 
  left_join(hab_tab) %>% 
  mutate(new_hab=hab) %>% 
   select(Species,new_hab)

# Temperature data can be generated with gbif_temp.R and deep_temp.R, or loaded from saved outputs.

if(F) source(gbif_temp.R)
if(F) source(deep_temp.R)
temp_dat <- readRDS("data/temp_dat.RDS") %>% mutate(source="surface")
deep_temp <- readRDS("data/deep_sp_with_woa.RDS") %>% mutate(source="woa") %>% rename(Species=species)

temp_dat <- temp_dat %>% 
  filter(!Species%in%deep_temp$Species) %>% 
  bind_rows(deep_temp)

dat_ <- temp_dat %>%
  left_join(dat %>% select(Species, l_body, l_brain, l_fec, fec_res, brain_res),
            by = "Species") %>%
  left_join(hab %>% select(new_hab, Species),
            by = "Species") %>%
  mutate(
    l_ranC = log10(range_C),
    l_minC = log10(min_C),
    l_maxC = log10(max_C),
    l_medC = log10(med_C)
  ) %>%
  drop_na(Species, new_hab, l_medC, l_ranC, brain_res, fec_res) 


# Prepare phylogeny for PGLS fitting
# Rescale branch lengths for numerical stability.
phy_pgls <- phy2
phy_pgls$edge.length <- phy_pgls$edge.length * 100

# Fit candidate PGLS models
# Compare models predicting relative brain size from relative fecundity, habitat,
# median temperature, temperature range, and habitat-by-fecundity interactions.
dat_pgls <- dat_ %>%
  select(Species, brain_res, fec_res, new_hab, l_medC, l_ranC) %>%
  mutate(Species = as.character(Species))


dat_pgls <- dat_pgls %>%
  mutate(
    fec_res_c = as.numeric(scale(fec_res, center = TRUE, scale = FALSE)),
    l_medC_c  = as.numeric(scale(l_medC,  center = TRUE, scale = FALSE)),
    l_ranC_c  = as.numeric(scale(l_ranC,  center = TRUE, scale = FALSE))
  ) %>% 
  mutate(new_hab=as.factor(new_hab))

phy_pgls <- keep.tip(phy_pgls,dat_pgls$Species)
forms <- list(
  m0 = brain_res ~ fec_res_c,
  m1 = brain_res ~ new_hab,
  m2 = brain_res ~ fec_res_c + new_hab,
  m3 = brain_res ~ fec_res_c + new_hab + l_medC_c ,
  m4 = brain_res ~ fec_res_c + new_hab + l_ranC_c,
  m5 = brain_res ~ fec_res_c + new_hab + l_medC_c + l_ranC_c,
  m6 = brain_res ~ fec_res_c * new_hab,
  m7 = brain_res ~ fec_res_c * new_hab + l_medC_c ,
  m8 = brain_res ~ fec_res_c * new_hab + l_ranC_c,
  m9 = brain_res ~ fec_res_c * new_hab + l_medC_c + l_ranC_c
)

fits <- purrr::imap(forms, ~ fit_pgls(.x, dat_pgls, phy_pgls))
modtab <- make_modtab(fits)

print(modtab)

best_name <- modtab$model[1]
best_name2 <- modtab$model[2]
best_name3 <- modtab$model[3]
best_name4 <- modtab$model[4]
best_fit_ml <- fits[[best_name]]

# Refit supported models with REML for final inference.
best_fit <- fit_pgls(formula = forms[[best_name]],dat_pgls,phy_pgls, meth = "REML")

best_fit2 <- fit_pgls(formula = forms[[best_name2]],dat_pgls,phy_pgls, meth = "REML")

best_fit3 <- fit_pgls(formula = forms[[best_name3]],dat_pgls,phy_pgls, meth = "REML")

best_fit4 <- fit_pgls(formula = forms[[best_name4]],dat_pgls,phy_pgls, meth = "REML")

cat("\nBest residual model:", best_name, "\n")
print(summary(best_fit))
cat("\nANOVA (best residual model):\n")
print(anova(best_fit))
print(anova(best_fit2))
print(anova(best_fit3))
print(anova(best_fit4))

# Model-output helper functions
# Convert GLS ANOVA and coefficient tables into tidy formats for reporting.
tidy_gls_anova <- function(fit, model_name) {
  anova(fit) %>%
    as.data.frame() %>%
    rownames_to_column("term") %>%
    as_tibble() %>%
    mutate(model = model_name) %>%
    rename(
      F_value = `F-value`,
      p_value = `p-value`
    ) %>%
    select(model, term, F_value, p_value)
}

tidy_gls_coef <- function(fit, model_name) {
  summary(fit)$tTable %>%
    as.data.frame() %>%
    rownames_to_column("term") %>%
    as_tibble() %>%
    mutate(model = model_name) %>%
    rename(
      estimate = Value,
      p_coef   = `p-value`
    ) %>%
    select(model, term, estimate, p_coef)
}


# Figures
# Build plotting labels, prediction intervals, and the main two-panel figure.

brain_exp <- expression(log[10] ~  M[br])

adj_brain_exp <- expression(paste("Adj.", log[10] ~  M[br]))
adj_brainres_exp <- expression(paste("Adj. Residual ", log[10] ~  M[br]))

bod_exp <- expression(log[10] ~  M[b])

fec_exp <- expression(log[10] ~  Fec.)

brain_res_exp <- expression("Residual " ~ log[10] ~ M[br])
fec_res_exp <- expression(F)

# Prediction helper
# Compute fixed-effect fitted values and confidence intervals from a GLS model.
pred_ci_gls <- function(fit, newdata, level = 0.95) {
  tt <- delete.response(terms(fit))
  X  <- model.matrix(tt, newdata)
  
  beta <- coef(fit)
  V    <- vcov(fit)
  
  fitv <- as.vector(X %*% beta)
  sev  <- sqrt(diag(X %*% V %*% t(X)))
  
  alpha <- 1 - level
  z <- qnorm(1 - alpha / 2)
  
  bind_cols(
    newdata,
    tibble(
      fit   = fitv,
      se    = sev,
      lower = fitv - z * sev,
      upper = fitv + z * sev
    )
  )
}

# Habitat color palette.

pal <- park_palette("Badlands", length(levels(dat_pgls$new_hab)))
names(pal) <- levels(dat_pgls$new_hab)

# Figure 1.

p_res<- dat_pgls %>% 
  ggplot(aes(fec_res_c ,brain_res  ,col=new_hab))+
  geom_point(alpha=0.5) +
  scale_color_manual(values = pal)+
  geom_smooth(aes(fec_res_c,brain_res),method="lm",se=F,inherit.aes = F,col="black")+
  geom_abline(slope = coef(fits[[1]])["fec_res_c"],intercept = coef(fits[[1]])[1],linetype=3)+
  labs(
    x = fec_exp,
    y = brain_exp,
    color = "Habitat",
  )+
  theme_classic()


# Panel A: relative fecundity effect.
pred_res <- expand.grid(
  fec_res_c = seq(
    min(dat_pgls$fec_res_c, na.rm = TRUE),
    max(dat_pgls$fec_res_c, na.rm = TRUE),
    length.out = 200
  ),
  new_hab = levels(dat_pgls$new_hab)
) %>%
  as_tibble()

pred_res <- pred_ci_gls(best_fit, pred_res)

p_res_fec <- ggplot(dat_pgls, aes(x = fec_res_c, y = brain_res)) +
  geom_point(color = "gray35", alpha = 0.45, size = 1.8) +
  geom_ribbon(
    data = pred_res,
    aes(y=fit,ymin = lower, ymax = upper, fill = new_hab, group = new_hab),
    alpha = 0.18,
    inherit.aes = T
  ) +
  geom_line(
    data = pred_res,
    aes(y = fit, color = new_hab, group = new_hab),
    linewidth = 1.2
  ) +
  scale_color_manual(values = pal, labels = levels(dat_pgls$new_hab)) +
  scale_fill_manual(values = pal, labels = levels(dat_pgls$new_hab)) +
  theme_classic(base_size = 13) +
  labs(
    x = fec_res_exp,
    y = "Encephalization",
    color = "Habitat",
    fill = "Habitat"
  ) +
  theme(
    plot.title = element_text(face = "bold"),
    legend.position = c(0.85,.185),
    legend.text = element_text(size=8)
  )

p_res_fec 
# Panel B: habitat effect from adjusted means.


b0   <- coef(best_fit)["(Intercept)"]
b_fec  <- coef(best_fit)["fec_res_c"]

dat_res_adj <- dat_pgls %>%
  mutate(
    brain_adj_hab = brain_res - b_fec * fec_res
  )

emm_res <- emmeans(best_fit, ~ new_hab, mode = "df.error",data=dat_pgls)
emm_res_df <- as.data.frame(emm_res)

pairs_res <- pairs(emm_res)

pairs_df <- as.data.frame(pairs_res)

sig_res<- pairs_df %>%
  separate(contrast, into = c("group1","group2"), sep = " - ") %>%
  mutate(
    label = case_when(
      p.value < 0.001 ~ "***",
      p.value < 0.01  ~ "**",
      p.value < 0.05  ~ "*",
      TRUE ~ "ns"
    )
  )

ymax <- max(emm_res_df$upper.CL)

sig_res <- sig_res %>%
  mutate(
    y.position = ymax + seq(0.02, 0.12, length.out = n())
  )

ylim_range <- range(emm_res_df$lower.CL, emm_res_df$upper.CL)*2

p_res_hab <- 
  dat_res_adj %>% 
  ggplot() +
  geom_beeswarm(aes(x = new_hab,y=brain_adj_hab,col=new_hab),size=2,alpha=0.1)+
  geom_errorbar(
    data=emm_res_df,
    aes(x=new_hab,ymin = lower.CL, ymax = upper.CL),
    width = 0.15
  ) +
  geom_point(data=emm_res_df, aes(x = new_hab, y = emmean, color = new_hab),size = 3) +
  stat_pvalue_manual(
    sig_res,
    label = "label",
    tip.length = 0.04,step.increase = 0.1,
  ) +
  scale_color_manual(values = pal) +
  coord_cartesian(
    ylim = ylim_range,
    clip = "off"
  ) +
  theme_classic(14) +
  theme(
    plot.margin = margin(60,10,10,10),
    legend.position = "none",
    axis.text.x = element_text(angle = 45, hjust = 1)
  )+
  labs(
    x = "",
    y = "Adj. Encephalization"
  )



fig_res <- plot_grid(p_res_fec,p_res_hab,labels = c("A","B"),rel_widths = c(1.35,1))

fig_res

ggsave("manuscript/Figure1.pdf",h=4.5,w=8.5)
ggsave("figures/Figure2.png",h=4.5,w=8.5)

# Tables


res_cap <- "Pairwise comparisons of habitat effects on brain-size residuals. Differences among habitats were evaluated using estimated marginal means from the best fitting phylogenetic generalized least-squares (PGLS) model, controlling for the fecundity covariate. Values represent pairwise contrasts in adjusted mean brain mass residuals (estimate $\\pm$ SE), with associated t-ratios and P-values corrected for multiple comparisons. Negative estimates indicate lower relative brain size in the first habitat listed. Only the contrast between freshwater and reef habitats was statistically significant (P $<$ 0.05), while all other comparisons were not significant."

pairs_df%>% 
  data.frame %>% 
  xtable(digits = 2,caption = res_cap) %>% 
  print.xtable(file="figures/TableS4.tex",caption.placement = "top",include.rownames = F,table.placement = NULL,size = "\\small")

pairs_df %>%
  mutate(across(c(estimate, SE, t.ratio, p.value), ~ round(.x, 2))) %>%
  data.frame() %>%
  kable %>% 
  kableExtra::kable_classic()

# Model-list tables.

tibble(`model name`=paste0("residuals ",names(forms)), `model`=forms %>% as.character) %>%   
  kable %>% 
  kableExtra::kable_classic()

tibble(`model name`=paste0("allometric ",names(forms_allo)), `model`=forms_allo %>% as.character) %>%   
  kable %>% 
  kableExtra::kable_classic()

# Model comparison table
# Convert model formulas to compact table labels.
pretty_formula <- function(formula) {
  f <- paste(deparse(formula), collapse = " ")
  
  f <- gsub("brain_res", "E", f)
  f <- gsub("fec_res_c", "F", f)
  f <- gsub("new_hab", "hab", f)
  f <- gsub("l_medC_c", "log10Tm", f)
  f <- gsub("l_ranC_c", "log10Tr", f)
  f <- gsub("\\*", " × ", f)
  f <- gsub("\\s+", " ", f)
  trimws(f)
}

# Tidy ANOVA and coefficient outputs.
tidy_gls_anova <- function(fit, model_name) {
  anova(fit) %>%
    as.data.frame() %>%
    rownames_to_column("term") %>%
    as_tibble() %>%
    mutate(model = model_name) %>%
    rename(
      F_value = `F-value`,
      p_value = `p-value`
    ) %>%
    select(model, term, F_value, p_value)
}

fit=best_fit4
model_name="m6"
tidy_gls_coef <- function(fit, model_name) {
  summary(fit)$tTable %>%
    as.data.frame() %>%
    rownames_to_column("term") %>%
    as_tibble() %>%
    mutate(model = model_name) %>%
    rename(
      estimate = Value,
      p_coef   = `p-value`
    ) %>%
    select(model, term, estimate, p_coef)
}

# Collect ANOVA and coefficient results for supported models.

eq_mods <- modtab %>% filter(deltaAIC<=2) %>% pull(model)

anova_long <- bind_rows(
  tidy_gls_anova(best_fit,  "m2"),
  tidy_gls_anova(best_fit2, "m3"),
  tidy_gls_anova(best_fit3,  "m4"),
  tidy_gls_anova(best_fit4, "m6")
)

coef_long <- bind_rows(
  tidy_gls_coef(best_fit,  "m2"),
  tidy_gls_coef(best_fit2, "m3"),
  tidy_gls_coef(best_fit3,  "m4"),
  tidy_gls_coef(best_fit4, "m6")
)

# Merge ANOVA and coefficient summaries into one term-level column.
combined_long <- anova_long %>%
  filter(term != "(Intercept)") %>%
  left_join(coef_long, by = c("model", "term")) %>%
  mutate(
    F_value  = round(F_value, 2),
    p_value  = round(p_value, 3),
    estimate = round(estimate, 3),
    stat = paste0(
      "b=", sprintf("%.3f", estimate),
      ", F=", sprintf("%.2f", F_value),
      ", p=", sprintf("%.3f", p_value)
    )
  ) %>%
  select(model, term, stat)

# Convert term summaries to wide format.
anova_wide <- combined_long %>%
  pivot_wider(
    names_from  = term,
    values_from = stat
  )

# Join term summaries to the model-comparison table and format for LaTeX.
modtab_final <- modtab %>%
  mutate(
    formula_pretty = purrr::map_chr(model, ~ pretty_formula(forms[[.x]])),
    logLik   = round(logLik, 2),
    AIC      = round(AIC, 2),
    lambda   = round(lambda, 3),
    deltaAIC = round(deltaAIC, 2),
    weight   = round(weight, 3)
  ) %>%
  left_join(anova_wide, by = "model") %>%
  rename(
    `F` = fec_res_c,
    habitat   = new_hab,
    `T_m`        = l_medC_c,
    `F x habitat`=`fec_res_c:new_hab`
  ) %>%
  select(
    model,
    formula_pretty,
    df, logLik, AIC, lambda, deltaAIC, weight,
    `F`, habitat, `T_m`,`F x habitat`
  )

print(modtab_final)

modtab_final %>% 
  kable %>% 
  kable_classic_2()

modtab_cap <- 'Competing phylogenetic generalized least-squares (PGLS) models explaining variation in brain-size residuals ($E$)  compared using Akaike’s Information Criterion (AIC). Models include effects of fecundity residuals ($F$), habitat, and the median and range of sea-surface temperature ("$T_m$" and "$T_r$", respectively). For each model, we report the number of estimated parameters (df), log-likelihood, AIC, Pagel’s $\\lambda$, $\\Delta$AIC, and Akaike weighth. For the two best fitting and equivocal models ($\\Delta$AIC$<$2), we report ANOVA F and P values for included terms'

modtab_final <- modtab_final %>%
  mutate(
    F = gsub(",\\s*", " \\\ ", F),
    habitat = gsub(",\\s*", " \\\ ", habitat),
    T_m = gsub(",\\s*", " \\\ ", T_m),
    `F x habitat` = gsub(",\\s*", " \\\ ", `F x habitat`)
  )

wrap_cell <- function(x) {
  paste0("\\makecell{", gsub(",\\s*", " \\\ ", x), "}")
}

modtab_final <- modtab_final %>%
  mutate(
    F = wrap_cell(F),
    habitat = wrap_cell(habitat),
    T_m = wrap_cell(T_m),
    `F x habitat` = wrap_cell(`F x habitat`)
  )
sink("manuscript/Table2.tex")
cat("\\setlength{\\extrarowheight}{2pt}\n")
cat("\\renewcommand{\\arraystretch}{1.2}\n")
modtab_final %>% 
  data.frame() %>% 
  xtable(digits = 2, caption = modtab_cap) %>% 
  print.xtable(
    caption.placement = "top",
    include.rownames = FALSE,
    table.placement = NULL,
    size = "\\small",
    sanitize.text.function = identity   # CRITICAL
  )
sink()
while (sink.number() > 0) sink()
flush.console()

