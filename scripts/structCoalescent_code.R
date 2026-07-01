if ( !require( devtools, quietly = TRUE ) ){
  install.packages("devtools")
}
devtools::install_github("IanPRoberts/StructCoalescent")
set.seed(1000)

library(StructCoalescent)


treedata <- treeio::read.beast( "analysis/BEAST/outputs/PHL_explore7and8_subsampled.hipstr.tre")

strphylo <- as.strphylo( treedata )
