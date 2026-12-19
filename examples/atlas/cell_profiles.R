# Summarize cell clusters and donor representation in a simulated count matrix.
# Synthetic inputs only. Outputs go to a dedicated directory under the working directory.
# Run: Rscript examples/atlas/cell_profiles.R
# Requires: base R.

set.seed(1729)
out <- "atlas_cell_profiles"
dir.create(out, showWarnings = FALSE)
save_table <- function(x, name) write.csv(x, file.path(out, paste0(name, ".csv")), row.names = FALSE)

# Two synthetic cell populations across eight donors, using count summaries only.
n <- 400
donor <- rep(1:8,each=50)
truth <- rep(c("A","B"),n/2)
mu <- 1 + 4*outer(1:100,truth,function(i,t) (i<=15&t=="A")|(i>15&i<=30&t=="B"))
counts <- matrix(rpois(length(mu),mu),100)
stopifnot(all(colSums(counts)>0))
save_table(data.frame(feature=1:100,counts),"counts")
norm <- log1p(sweep(counts,2,colSums(counts),"/")*10000)
pc <- prcomp(t(norm),rank.=10)$x
cluster <- kmeans(pc,centers=2,nstart=15)$cluster
save_table(data.frame(cell=1:n,donor,truth,cluster,pc),"cells")
save_table(as.data.frame(table(donor,cluster)),"representation")
pdf(file.path(out,"clusters.pdf"))
plot(pc[,1:2],col=cluster,pch=16,main="Synthetic cell profiles")
dev.off()
print(table(truth,cluster))

