##Plant dietary analysis  
Bowtie2 with the options: '--sensitive --end-to-end -k 2' is used to align reads to genomes.

Then alignments will be filtered according to the following criteria:

1.Paired-reads align on the same contig;
2.unique alignment;
3.Alignment identity = 1(100%), Identity = 100 * MatchedBases / (MatchedBases + Substituions + Insertions + Deletions)
4.Genomes which supported by at least 2 paired-end reads are retained for further analysis.
Finally, the relative abundance of each genome in the sample is calculated using the following formula: rel_ab = (genome_alignment_num/genome_size) / sum(genome_alignment_num/genome_size) * 100


#Create bowtie2 index of plant reference genome
mkdir 1.index
cat ${plant_fa} > 1.index/merge.fna
bowtie2-build --threads 4 1.index/merge.fna 1.index/merge_bowtie2_index > 1.index/index.log
python rules/genome_len.py -i ${plant_fa} -o 1.index/genome_contig_length.txt
python rules/profile_bowtie2.py -x 1.index/merge_bowtie2_index -r1 ${fq1} -r2 ${fq2} -contig 1.index/genome_contig_length.txt -t 8 -i 1 -n 2 -o ${sampleid_outputPrefix}





#Calculation of relative abundance non-redundant genes and KO
#gene predict 
mkdir 1.gff 2.protein 3.nucleotide 4.stats
prodigal -i ${contig} -f gff -o "1.gff/${sampleid}.contig.gff" -a "2.protein/${sampleid}.contig.faa" -d "3.nucleotide/${sampleid}.contig.fa" -p ${p_Parameters} -s "4.stats/${sampleid}.contig.stat.txt"

#constructed non-redundant gene catalog constructed
mmseqs easy-linclust ${gene_file} ${base_name}.90 tmp --min-seq-id 0.9 -c 0.8 --cov-mode 1 --threads 8 --cluster-mode 2 --kmer-per-seq 80 --split-memory-limit 120G

#build non-redundant genes index 
salmon index -t ${base_name}.90 -k 31 -p 16 -i ${index} > salmon_index.log 2>&1

#gene profile  
salmon quant -i ${index} -l A -p 4 --meta -1 ${r1} -2 ${r2} -o ${sampleid_outputPrefix} 2>"${sampleid_outputPrefix}.log"
salmon quantmerge --quants ${quant_result}/* -o "${outputPrefix}.gene.TPM"

#KEGG Orthology abundance calculation  
exec_annotation -f detail -o ${sampleid}.detail.kegg.txt -p ${database}  -k ${ko_list} --tmp-dir "tmp/${sampleid}" --cpu 8 -E 1e-5 ${contig}
exec_annotation -f mapper -o ${sampleid}.mapper.kegg.txt -p ${database}  -k ${ko_list} --tmp-dir "tmp/${sampleid}" --cpu 8 -E 1e-5 ${contig}
#For each KO, the total abundance was computed by summing the abundance values of every gene annotated with that KO. 



#Genome annotation
#Species annotation
gtdbtk classify_wf --skip_ani_screen --genome_dir {SGB_file} --out_dir ${result} --cpus 32 --extension fa --keep_intermediates

#Cryptobacteroides genome phylogenetic tree
gtdbtk infer --msa_file ${result}/align/gtdbtk.bac120.user_msa.fasta.gz --out_dir tree_bac_Cryptobacteroides --cpus 28 --prefix Cryptobacteroides

#Functional annotation
#kegg 
exec_annotation -f detail -o ${SGB}.detail.kegg.txt -p ${database}  -k ${ko_list} --tmp-dir "tmp/${SGB}" --cpu 8 -E 1e-5 ${SGB}
exec_annotation -f mapper -o ${SGB}.mapper.kegg.txt -p ${database}  -k ${ko_list} --tmp-dir "tmp/${SGB}" --cpu 8 -E 1e-5 ${SGB}

#CAZymes
dbcan_utils gff_fix -i ${faa_file} -g ${prefix}.contig.gff
run_dbcan easy_substrate --input_raw_data ${faa_file} --mode protein  --input_gff ${fix_gff_file} --gff_type prodigal   --output_dir ${prefix}.dbCAN --db_dir ${DB}  --threads 2



##Construction and analysis of microbial co-occurrence networks 
library(phyloseq)
library(igraph)
library(network)
library(sna)
library(tidyverse)
library(ggClusterNet)
library(devtools)
library(SpiecEasi)
library(Biostrings)
library(readxl)
library(tidyverse)
library(ggClusterNet)
library(phyloseq)
library(igraph)
library(tidyfst)

#TAN_host，the Tibetan antelope as an example, other hosts use the same code
rm(list = ls())
setwd("D:/TAN")
#core SGB
metadata = read.delim("./TAN_treatment_host.txt",row.names = 1,check.names = FALSE)
otutab = read.delim("./TAN_255sample_corebacSGBabu_ncm_input.txt", row.names=1,check.names = FALSE)
taxonomy = read.delim("./TAN_corebac_classification.txt", row.names=1,check.names = FALSE ,header = T)
tree  = read_tree("./TAN_bac.unrooted.tree")
head(taxonomy)



ps = phyloseq(sample_data(metadata),
              otu_table(as.matrix(otutab), taxa_are_rows=TRUE),
              tax_table(as.matrix(taxonomy)),
              phy_tree(tree))#,
# refseq(rep)
print(ps)

tab.r = network.pip(
  ps = ps,
  N = 0,
  big = TRUE,
  select_layout = FALSE,
  layout_net = "model_igraph",
  r.threshold = 0.6,
  p.threshold = 0.05,
  maxnode = 2,
  method = "spearman",

  label = FALSE,
  lab = "elements",
  group = "Group",
  fill = "Phylum",
  size = "igraph.degree",
  zipi = TRUE,
  ram.net = TRUE,
  clu_method = "cluster_fast_greedy",
  step = 100,
  R=10,
  ncpus = 6
)

plot = tab.r[[1]]
p0 = plot[[1]]
#zipi
p0.1 = plot[[2]]
p0.2 = plot[[3]]

dat = tab.r[[2]]
cortab = dat$net.cor.matrix$cortab

saveRDS(cortab,"host/model_igraph2/0.cor.matrix.TAN_host.coreSGB.spearman.model_igraph2.ALL.rds")
cor = readRDS("./host/model_igraph2/0.cor.matrix.TAN_host.coreSGB.spearman.model_igraph2.ALL.rds")

dat = module.compare.net.pip(
  ps = NULL,
  corg = cortab,
  degree = TRUE,
  zipi = FALSE,
  r.threshold= 0.8,
  p.threshold=0.05,
  method = "spearman",
  padj = F,
  n = 3)
res = dat[[1]]
head(res)

dat = tab.r[[2]]
node = dat$net.cor.matrix$node
edge = dat$net.cor.matrix$edge
head(edge)

write.csv(node, "host/model_igraph2/1.TAN_host.coreSGB.model_igraph2.node.csv")
write.csv(edge, "host/model_igraph2/1.TAN_host.coreSGB.model_igraph2.edge.csv")
node <- read.csv("host/model_igraph2/1.TAN_host.coreSGB.model_igraph2.node.csv")

resu  = module_display.2(
  pst = ps,
  #corg = NULL,
  Top = 0 , 
  method = "spearman" , 
  method.clu = "cluster_fast_greedy",
  r.threshold = 0.6,
  p.threshold = 0.05,
  select.mod = "no",
  num = 0, 
  leg.col = 3
)

dat_module = resu[[5]]
write.csv(dat_module, "host/model_igraph2/1.TAN_host.coreSGB.model_igraph2.module.csv")

rm(list = ls())
cor = readRDS("D:/TAN/host/model_igraph2/0.cor.matrix.TAN_host.coreSGB.spearman.model_igraph2.ALL.rds")
cor1 = cor[[1]]
result = nodeEdge(cor = cor1)
edge = result[[1]]
node = result[[2]]
igraph  = igraph::graph_from_data_frame(edge, directed = FALSE, vertices = node)
dat = net_properties.4(igraph,n.hub = F)

write.csv(cbind(Property = rownames(dat), dat), "D:/TAN/host/model_igraph2/TAN_host_network_properties.csv", row.names = FALSE)


#Association analysis using Microbiome Multivariable Associations with Linear Models (MaAsLin3)

#TAN_host，the Tibetan antelope as an example, other hosts use the same code
library(maaslin3)
packageVersion("maaslin3")
ph_TAN <- read.csv("/data/work/QTP/maaslin3/TAN/Maaslin3_qtp_TA_255sample.csv", head = TRUE, row.names = 1,check.names=FALSE)
SGB_TAN <- read.csv("/data/workQTP/maaslin3/TAN/qtp_TA_255sample_relabu.csv", head = TRUE, row.names = 1,check.names=FALSE)
input_TAN_data = as.data.frame(SGB_TAN)
input_TAN_metadata = as.data.frame(ph_TAN)

output_dir <- "/data/work/QTP/maaslin3/TAN/elevation_group/SGB"
fit_out <- maaslin3(input_data = input_TAN_data,
                    input_metadata = input_TAN_metadata,
                    output = output_dir,
                    fixed_effects = c("elevation_group"),
                    reference = c("elevation_group,4-4.5KM"),
                    random_effects = c("sampled_place"),
                    normalization = "TSS",
                    transform = "LOG",
                    warn_prevalence = TRUE,
                    augment = TRUE,
                    standardize = TRUE,
                    max_significance = 0.1,
                    median_comparison_abundance = TRUE,
                    median_comparison_prevalence = FALSE,
                    max_pngs = 250,
                    cores = 4)


#Community assembly processes inferred by Phylogenetic bin-based null model
#All other parameters used the default settings from the reference example script (Section 9.5 in icamp.test.backup20220808.r from the iCAMP1 GitHub repository https://github.com/DaliangNing/iCAMP1/blob/master/Examples/SimpleOTU/icamp.test.backup20220808.r)

#TAN_host，the Tibetan antelope as an example, other hosts use the same code
rm(list=ls())
.libPaths("/opt/software/miniforge/envs/icamp_env/lib/R/library")
library(iCAMP)
library(ape)
packageVersion("iCAMP")
t0=Sys.time() # to calculate time cost

wd="/data/work/TAN"
com.file="TAN_255sample_8039SGBabu_ncm_input.txt"
tree.file="TAN_bac.unrooted.tree"
clas.file="TAN_8001bac_classification.txt"
treat.file="TAN_treatment.txt"
env.file="TAN_environment.txt"

save.wd="/data/work/TAN_result"
if(!dir.exists(save.wd)){dir.create(save.wd)}
prefix="TAN_result" 
rand.time=1000  
nworker=64 

comm=t(read.table(com.file, header = TRUE, sep = "\t", row.names = 1,
                  as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
                  check.names = FALSE))
tree=read.tree(file = tree.file)
clas=read.table(clas.file, header = TRUE, sep = "\t", row.names = 1,
                as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
                check.names = FALSE)
treat=read.table(treat.file, header = TRUE, sep = "\t", row.names = 1,
                 as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
                 check.names = FALSE)
env=read.table(env.file, header = TRUE, sep = "\t", row.names = 1,
               as.is = TRUE, stringsAsFactors = FALSE, comment.char = "",
               check.names = FALSE) 

sampid.check=match.name(rn.list=list(comm=comm,treat=treat,env=env))
treat=sampid.check$treat
comm=sampid.check$comm
comm=comm[,colSums(comm)>0,drop=FALSE] 
env=sampid.check$env 

spid.check=match.name(cn.list=list(comm=comm),rn.list=list(clas=clas),tree.list=list(tree=tree))
comm=spid.check$comm
clas=spid.check$clas
tree=spid.check$tree

setwd(save.wd)
if(!file.exists("pd.desc")) 
{
  pd.big=iCAMP::pdist.big(tree = tree, wd=save.wd, nworker = nworker)
}else{
  pd.big=list()
  pd.big$tip.label=read.csv(paste0(save.wd,"/pd.taxon.name.csv"),row.names = 1,stringsAsFactors = FALSE)[,1]
  pd.big$pd.wd=save.wd
  pd.big$pd.file="pd.desc"
  pd.big$pd.name.file="pd.taxon.name.csv"
}

setwd(save.wd)
niche.dif=iCAMP::dniche(env = env,comm = comm,method = "niche.value",
                        nworker = nworker,out.dist=FALSE,bigmemo=TRUE,
                        nd.wd=save.wd)

ds = 0.2 
bin.size.limit = 24 
if(!ape::is.rooted(tree))
{
  tree.rt=iCAMP::midpoint.root.big(tree = tree, pd.desc = pd.big$pd.file,
                                   pd.spname = pd.big$tip.label,pd.wd = pd.big$pd.wd,
                                   nworker = nworker)
  tree=tree.rt$tree
}
phylobin=taxa.binphy.big(tree = tree, pd.desc = pd.big$pd.file,pd.spname = pd.big$tip.label,
                         pd.wd = pd.big$pd.wd, ds = ds, bin.size.limit = bin.size.limit,
                         nworker = nworker)

sp.bin=phylobin$sp.bin[,3,drop=FALSE]
sp.ra=colMeans(comm/rowSums(comm))
abcut=10e-5 # you may remove some species, if they are too rare to perform reliable correlation test.
commc=comm[,colSums(comm)>=abcut,drop=FALSE]
dim(commc)
spname.use=colnames(commc)
binps=iCAMP::ps.bin(sp.bin = sp.bin,sp.ra = sp.ra,spname.use = spname.use,
                    pd.desc = pd.big$pd.file, pd.spname = pd.big$tip.label, pd.wd = pd.big$pd.wd,
                    nd.list = niche.dif$nd,nd.spname = niche.dif$names,ndbig.wd = niche.dif$nd.wd,
                    cor.method = "pearson",r.cut = 0.1, p.cut = 0.05, min.spn = 5)
if(file.exists(paste0(prefix,".PhyloSignalSummary.csv"))){appendy=TRUE;col.namesy=FALSE}else{appendy=FALSE;col.namesy=TRUE}
write.table(data.frame(ds=ds,n.min=bin.size.limit,binps$Index),file = paste0(prefix,".PhyloSignalSummary.csv"),
            append = appendy, quote=FALSE, sep=",", row.names = FALSE,col.names = col.namesy)
if(file.exists(paste0(prefix,".PhyloSignalDetail.csv"))){appendy2=TRUE;col.namesy2=FALSE}else{appendy2=FALSE;col.namesy2=TRUE}
write.table(data.frame(ds=ds,n.min=bin.size.limit,binID=rownames(binps$detail),binps$detail),file = paste0(prefix,".PhyloSignalDetail.csv"),
            append = appendy2, quote = FALSE, sep = ",", row.names = FALSE, col.names = col.namesy2)

comra=comm/rowSums(comm)
prefixra=paste0(prefix,"RA")
bin.size.limit = 24 
icres6=iCAMP::icamp.big(comm=comra,tree=tree,pd.desc=pd.big$pd.file, pd.spname=pd.big$tip.label, pd.wd=pd.big$pd.wd,
                        rand=rand.time,prefix=prefixra,ds=0.2,pd.cut=NA,sp.check=TRUE,
                        phylo.rand.scale="within.bin",taxa.rand.scale="across.all",
                        phylo.metric="bMPD",sig.index="Confidence",
                        bin.size.limit=bin.size.limit,nworker=64,
                        rtree.save=FALSE,detail.save=TRUE,qp.save=FALSE,detail.null=FALSE,
                        ignore.zero=TRUE,output.wd=save.wd,correct.special=TRUE,unit.sum=rowSums(comra),
                        special.method="depend",ses.cut = 1.96,rc.cut = 0.95,conf.cut=0.975,
                        omit.option="no",meta.ab=NULL, taxo.metric="bray", transform.method=NULL,
                        logbase=2, dirichlet=TRUE)

icbin=iCAMP::icamp.bins(icamp.detail = icres6$detail,treat = treat,
                 clas=clas,silent=FALSE, boot = TRUE,
                 rand.time = rand.time,between.group = TRUE)
save(icbin,file = paste0(prefix,".iCAMP.Summary.rda")) # just to archive the result. rda file is automatically compressed, and easy to load into R.
write.csv(icbin$Pt,file = paste0(prefix,".ProcessImportance_EachGroup.csv"),row.names = FALSE)
write.csv(icbin$Ptk,file = paste0(prefix,".ProcessImportance_EachBin_EachGroup.csv"),row.names = FALSE)
write.csv(icbin$Ptuv,file = paste0(prefix,".ProcessImportance_EachTurnover.csv"),row.names = FALSE)
write.csv(icbin$BPtk,file = paste0(prefix,".BinContributeToProcess_EachGroup.csv"),row.names = FALSE)
write.csv(data.frame(ID=rownames(icbin$Class.Bin),icbin$Class.Bin,stringsAsFactors = FALSE),
          file = paste0(prefix,".Taxon_Bin.csv"),row.names = FALSE)
write.csv(icbin$Bin.TopClass,file = paste0(prefix,".Bin_TopTaxon.csv"),row.names = FALSE)

i=1
treat.use=treat[,i,drop=FALSE]
icamp.result=res$CbMPDiCBraya
icboot=iCAMP::icamp.boot(icamp.result = icamp.result,treat = treat.use,rand.time = rand.time,
                         compare = TRUE,silent = FALSE,between.group = TRUE,ST.estimation = TRUE)
save(icboot,file=paste0(prefix,".iCAMP.Boot.",colnames(treat)[i],".rda"))
write.csv(icboot$summary,file = paste0(prefix,".iCAMP.BootSummary.",colnames(treat)[i],".csv"),row.names = FALSE)
write.csv(icboot$compare,file = paste0(prefix,".iCAMP.Compare.",colnames(treat)[i],".csv"),row.names = FALSE)
