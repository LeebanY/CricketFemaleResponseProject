library(tidyverse)

# get read mapping from STAR.
uniq_mapping <- read_table("MappingEfficiency.txt")


ggplot(uniq_mapping, aes(x=Genome, y=UniquelyMappedPercentage))+
  geom_boxplot()+geom_jitter()+
  theme_bw()

uniq_mapping %>%
  group_by(Genome) %>%
  summarise(mean_map=mean(UniquelyMappedPercentage, na.rm=T))

t.test(UniquelyMappedPercentage ~ Genome, data = uniq_mapping)
wilcox.test(UniquelyMappedPercentage ~ Genome, data = uniq_mapping) 
