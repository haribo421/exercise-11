d <- read_tsv("https://raw.githubusercontent.com/difiore/ada-datasets/main/Mammal_lifehistories_v2.txt")
glimpse(d)

# caterogical variables: order, family, genus, species
# numerical variables: mass, gestation, newborn, weaning, wean mass, AFR, max life, litter size, litters/year, refs

install.packages("naniar")
library(naniar)
library(skimr)
library(MuMIn)
library(broom)

d <- d |>
  replace_with_na_all(condition = ~ .x == -999)
skim(d)

d <- d %>%
  select(-`litter size`, -refs) %>%
  rename(
    `maxlife(mo)` = `max. life(mo)`,
    `weanmass(g)` = `wean mass(g)`
  )

d <- d %>%
  mutate(across(where(is.numeric), log))

skim(d)

m_gest <- lm(`gestation(mo)` ~ `mass(g)`, data = d, na.action = na.exclude)
m_wean <- lm(`weaning(mo)` ~ `mass(g)`, data = d, na.action = na.exclude)
m_afr  <- lm(`AFR(mo)` ~ `mass(g)`, data = d, na.action = na.exclude)
m_life <- lm(`maxlife(mo)` ~ `mass(g)`, data = d, na.action = na.exclude)

m_newborn <- lm(`newborn(g)` ~ `mass(g)`, data = d, na.action = na.exclude)
m_weanmass <- lm(`weanmass(g)` ~ `mass(g)`, data = d, na.action = na.exclude)

d <- d %>%
  mutate(
    relGest = resid(m_gest),
    relWean = resid(m_wean),
    relAFR = resid(m_afr),
    relLife = resid(m_life),
    relNewbornMass = resid(m_newborn),
    relWeaningMass = resid(m_weanmass)
  )


ggplot(d, aes(x = order, y = relLife)) +
  geom_boxplot() +
  coord_flip() +
  labs(x = "Order", y = "Residual max lifespan")

ggplot(d, aes(x = order, y = relNewbornMass)) +
  geom_boxplot() +
  coord_flip() +
  labs(x = "Order", y = "Residual newborn mass")

ggplot(d, aes(x = order, y = relWeaningMass)) +
  geom_boxplot() +
  coord_flip() +
  labs(x = "Order", y = "Residual weaning mass")

life_by_order <- d %>%
  group_by(order) %>%
  summarize(mean_relLife = mean(relLife, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_relLife))

newborn_by_order <- d %>%
  group_by(order) %>%
  summarize(mean_relNewbornMass = mean(relNewbornMass, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_relNewbornMass))

weaning_by_order <- d %>%
  group_by(order) %>%
  summarize(mean_relWeaningMass = mean(relWeaningMass, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(mean_relWeaningMass))

life_by_order
newborn_by_order
weaning_by_order


d_life <- d %>%
  drop_na(`maxlife(mo)`, `gestation(mo)`, `newborn(g)`, `weaning(mo)`,
          `weanmass(g)`, `litters/year`, `mass(g)`)


options(na.action = "na.fail")

global_life <- lm(
  `maxlife(mo)` ~ `gestation(mo)` + `newborn(g)` + `weaning(mo)` +
    `weanmass(g)` + `litters/year` + `mass(g)`,
  data = d_life
)

life_set <- dredge(global_life, rank = "AICc")
life_set

get.models(life_set, subset = 1)[[1]]

top_life <- subset(life_set, delta <= 4)
top_life
nrow(top_life)

top_life_models <- get.models(life_set, subset = delta <= 4)

life_terms <- lapply(top_life_models, function(m) names(coef(m))[-1])
Reduce(intersect, life_terms)

avg_life <- model.avg(top_life_models)

summary(avg_life)
confint(avg_life)

life_coef <- summary(avg_life)$coefmat.full %>%
  as.data.frame() %>%
  rownames_to_column("term")

life_ci <- confint(avg_life) %>%
  as.data.frame() %>%
  rownames_to_column("term")

life_plot_df <- life_coef %>%
  left_join(life_ci, by = "term") %>%
  filter(term != "(Intercept)") %>%
  rename(
    estimate = Estimate,
    lower = `2.5 %`,
    upper = `97.5 %`
  )

ggplot(life_plot_df, aes(x = reorder(term, estimate), y = estimate)) +
  geom_point() +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2) +
  coord_flip() +
  labs(x = "Predictor", y = "Model-averaged coefficient",
       title = "Model-averaged coefficients for maxlife(mo)")

d_afr <- d %>%
  drop_na(`AFR(mo)`, `gestation(mo)`, `newborn(g)`, `weaning(mo)`,
          `weanmass(g)`, `litters/year`, `mass(g)`)

global_afr <- lm(
  `AFR(mo)` ~ `gestation(mo)` + `newborn(g)` + `weaning(mo)` +
    `weanmass(g)` + `litters/year` + `mass(g)`,
  data = d_afr
)

afr_set <- dredge(global_afr, rank = "AICc")
afr_set

get.models(afr_set, subset = 1)[[1]]

top_afr <- subset(afr_set, delta <= 4)
top_afr
nrow(top_afr)

top_afr_models <- get.models(afr_set, subset = delta <= 4)

afr_terms <- lapply(top_afr_models, function(m) names(coef(m))[-1])
Reduce(intersect, afr_terms)

avg_afr <- model.avg(top_afr_models)

summary(avg_afr)
confint(avg_afr)

afr_coef <- summary(avg_afr)$coefmat.full %>%
  as.data.frame() %>%
  rownames_to_column("term")

afr_ci <- confint(avg_afr) %>%
  as.data.frame() %>%
  rownames_to_column("term")

afr_plot_df <- afr_coef %>%
  left_join(afr_ci, by = "term") %>%
  filter(term != "(Intercept)") %>%
  rename(
    estimate = Estimate,
    lower = `2.5 %`,
    upper = `97.5 %`
  )

ggplot(afr_plot_df, aes(x = reorder(term, estimate), y = estimate)) +
  geom_point() +
  geom_errorbar(aes(ymin = lower, ymax = upper), width = 0.2) +
  coord_flip() +
  labs(x = "Predictor", y = "Model-averaged coefficient",
       title = "Model-averaged coefficients for AFR(mo)")

