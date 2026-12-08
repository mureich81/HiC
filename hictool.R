library(HiCool)
library(diffHic)
library(tidyverse)

sample_sheet <- read_csv("sample_sheet.csv") |>
  mutate(across(2:3, function(x) str_replace(x, "^.*?raw/", "./raw/")))

CTCF_unstim <- HiCool(
  sample_sheet$fastq_1[1],
  sample_sheet$fastq_2[1],
  restriction = 'MboI',
  binning = 10000,
  genome = 'mm10',
  output = './HiCool/',
  threads = 8,
)
