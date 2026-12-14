## Dictionaries for the spell check of the DESCRIPTION (utils:::aspell_package_description, which the incoming check
## of CRAN runs): R's own list of statistical terms and names, and the names in dflimit.rds, the authors of an article
## the Description cites.  The list is made by
##   saveRDS(c("Engle", "Granger", "Hylleberg", "Yoo"), ".aspell/dflimit.rds", version = 2)
description <- list(dictionaries = c("en_stats", "dflimit"))
