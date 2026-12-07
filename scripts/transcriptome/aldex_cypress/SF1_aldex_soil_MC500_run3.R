
library(here)
library(ALDEx2)

#load in Salmon Isoform counts

df <- read.table(here("salmon.isoform.counts.matrix"),
                 header=T, 
                 com='',
                 row.names=1,
                 check.names=F,
                 sep='\t')

#round to make integers

df <- round(df, digits = 0)

df.noOil <- df[,c(1:3, 7:9)]
df.Oil <- df[,c(4:6, 10:12)]

#for testing
#df.Live <- df.Live[c(1:500000),]
#df.Auto <- df.Auto[c(1:500000),]

#load in Experimental Conditions

#conds <- names(df) %>% 
#  colsplit(pattern = "_" ,
#           names = c("rm", "Soil", "rm2", "Oil", "Rep")) %>% 
#  select(-rm, -rm2)

#conditions
conds <- c(rep("Live", 3), rep("Auto", 3))

clr.mat <- aldex.clr(df.noOil, conds, mc.samples=500, denom="all", verbose=T, useMC = FALSE)
SF1_aldex_soil_MC500_run3.noOil <- aldex.effect(clr.mat, useMC = FALSE)

saveRDS(object = SF1_aldex_soil_MC500_run3.noOil, file = "SF1_aldex_soil_MC500_run3.noOil.rds")

rm(SF1_aldex_soil_MC500_run3.noOil)
rm(clr.mat)
gc()

clr.mat <- aldex.clr(df.Oil, conds, mc.samples=500, denom="all", verbose=T, useMC = FALSE)
SF1_aldex_soil_MC500_run3.Oil <- aldex.effect(clr.mat, useMC = FALSE)

saveRDS(object = SF1_aldex_soil_MC500_run3.Oil, file = "SF1_aldex_soil_MC500_run3.Oil.rds")


