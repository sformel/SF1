# for the selex dataset 

    data(selex)
    #subset for efficiency
    #selex <- selex[1201:1600,]
    conditions <- c(rep("NS", 7), rep("S", 7))
    x.test <- aldex.clr(selex, conditions, mc.samples=1000, denom="all")
    effect.test <- aldex.effect(x.test)

    ggplot(data = effect.test,
       aes(x = diff.win,
           y = diff.btw)) +
  geom_point(shape = 21, 
             aes(color = effect > 2 | effect < -2)) +
  geom_abline(intercept = 0, slope = -2, color = "gray") +
  geom_abline(intercept = 0, slope = 2, color = "gray") +
  geom_abline(intercept = 0, slope = -1, linetype = "dashed", color = "gray") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
  theme_bw() +
  scale_color_manual(values = c("black", "red")) +
  expand_limits(x = 0, y = 0)  

  ggsave("test_for_aldex_issue/selex1.png")

    
    library(phyloseq)    

    data("GlobalPatterns")
    
    df.ps <- prune_samples(sample_data(GlobalPatterns)$SampleType %in% c("Soil", "Sediment (estuary)"), GlobalPatterns)
    
    df.test <- otu_table(df.ps) %>% 
      as.data.frame()

    cond.ps <- sample_data(df.ps)$SampleType  %>% 
      as.vector()

    x.test <- aldex.clr(df.test, conds = cond.ps, mc.samples=1000, denom="all")
    effect.test <- aldex.effect(x.test)

    ggplot(data = effect.test,
       aes(x = diff.win,
           y = diff.btw)) +
  geom_point(shape = 21, 
             aes(color = effect > 2 | effect < -2)) +
  geom_abline(intercept = 0, slope = -2, color = "gray") +
  geom_abline(intercept = 0, slope = 2, color = "gray") +
  geom_abline(intercept = 0, slope = -1, linetype = "dashed", color = "gray") +
  geom_abline(intercept = 0, slope = 1, linetype = "dashed", color = "gray") +
  theme_bw() +
  scale_color_manual(values = c("black", "red")) +
  expand_limits(x = 0, y = 0)  

  ggsave("test_for_aldex_issue/globalpatterns1.png")        
    