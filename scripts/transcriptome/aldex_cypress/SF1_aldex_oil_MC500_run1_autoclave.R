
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

#df.Live <- df[,c(1:6)]
df.Auto <- df[,c(7:12)]

rm(df)
gc()

#for testing
#df.Live <- df.Live[c(1:500000),]
#df.Auto <- df.Auto[c(1:500000),]

#load in Experimental Conditions

#conds <- names(df) %>% 
#  colsplit(pattern = "_" ,
#           names = c("rm", "Soil", "rm2", "Oil", "Rep")) %>% 
#  select(-rm, -rm2)

#conditions
conds <- c(rep("No Oil", 3), rep("Oil Added", 3))

#clr.mat <- aldex.clr(df.Live, conds, mc.samples=500, denom="all", verbose=T, useMC = FALSE)
#SF1_aldex_oil_MC500_run1.Live <- aldex.effect(clr.mat, useMC = FALSE)

#saveRDS(object = SF1_aldex_oil_MC500_run1.Live, file = "SF1_aldex_oil_MC500_run1.Live.rds")

#rm(SF1_aldex_oil_MC500_run1.Live)
#rm(clr.mat)
#gc()

clr.mat <- aldex.clr(df.Auto, conds, mc.samples=500, denom="all", verbose=T, useMC = FALSE)
SF1_aldex_oil_MC500_run1.Autoclave <- aldex.effect(clr.mat, useMC = FALSE)

saveRDS(object = SF1_aldex_oil_MC500_run1.Autoclave, file = "SF1_aldex_oil_MC500_run1.Autoclave.rds")


