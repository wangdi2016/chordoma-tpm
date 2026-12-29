# Run from the Chordoma project root with TMPDIR set inside env.
stopifnot(!grepl("^(biowulf|helix|login)", Sys.info()[["nodename"]]))
dest <- 'results/public_tpm_comparison'
genes <- read.delim(file.path(dest,'per_gene.tsv'), check.names=FALSE, stringsAsFactors=FALSE)
positive <- subset(genes, positive_tumors>0)
stopifnot(nrow(positive)==32313, sum(positive$twofold_direction=="higher_in_38")==135,
          sum(positive$twofold_direction=="lower_in_38")==441)
wide <- positive$twofold_direction
ink <- '#142f40'
muted <- '#446073'
colors <- c(higher_in_38='#007876',lower_in_38='#b24720',under_twofold='#718698')
fmt <- function(v)formatC(v, big.mark=',', format='f',digits=2)
tr <- function(z) log10(z+0.01)
mkplot <- function() {
    par(family="Helvetica",mar=rep(0,4),xaxs='i',yaxs='i',bg='white',fg=ink,col=ink,xpd=NA)
    plot.new()
    plot.window(xlim=c(0,1200),ylim=c(0,800))
    put <- function(x,y,label,size=1,col=ink,bold=FALSE,adj=0) text(x,y,label,adj=c(adj,.5),font=if(bold)2 else 1,cex=size,col=col)
    put(50,757,"Mean gene expression in 32 chordoma tumors",1.98,bold=TRUE)
    put(50,713,"Each point compares the same gene using the published counts and two sets of Ensembl release 87 exon lengths.",1.05,muted)
    left <- 101
    base <- 122
    side <- 513
    loc <- function(z)side*(tr(z)+2)/7
    xx <- function(z) left+loc(z)
    yy <- function(z) base+loc(z)
    ticks <- c(0,.1,1,10,100,1000,10000,100000)
    labs <- c("0","0.1","1","10","100","1k","10k","100k")
    segments(xx(ticks),base,xx(ticks),base+side,col='#e1e9eb',lwd=.9)
    segments(left,yy(ticks),left+side,yy(ticks),col='#e1e9eb',lwd=.9)
    put(xx(ticks),base-20,labs,.86,muted,adj=.5)
    put(left-14,yy(ticks),labs,.86,muted,adj=1)
    put(left,base+side+26,'GRCh38 mean TPM',1.04,bold=TRUE)
    put(left+side/2,base-48,'GRCh37 mean TPM',1.04,bold=TRUE,adj=.5)
    for(key in c('under_twofold','higher_in_38','lower_in_38')){
        g <- positive[wide==key,]
        other <- key=='under_twofold'
        points(xx(g$mean_tpm37),yy(g$mean_tpm38),pch=if(other)16 else if(key=='higher_in_38')24 else 25,
               col=if(other)adjustcolor(colors[key],alpha.f=.19) else NA, bg=adjustcolor(colors[key],alpha.f=.73),
               cex=if(other).35 else .6)
    }
    segments(left,base,left+side,base+side,lty=2,col=ink,lwd=1.4)
    put(133,594,'Higher on GRCh38',.94,colors[1],TRUE)
    put(592,160,'Lower on GRCh38',.94,colors[2],TRUE,adj=1)
    bx <- 690
    put(bx,646,'How far did the estimates move?',1.33,bold=TRUE)
    points(rep(bx+7,3),c(607,575,543),pch=c(24,25,16),cex=1.03,bg=colors,col=colors)
    put(bx+27,607,'135 genes at least doubled on GRCh38',1)
    put(bx+27,575,'441 genes fell to half or less on GRCh38',1)
    put(bx+27,543,'31,737 genes differed by less than twofold',1)
    segments(bx-1,512,bx+16,512,lty=2,col=ink,lwd=1.5)
    put(bx+27,512,'Equal mean TPM',1)
    put(bx,448,'Examples across the 32 tumors',1.29,bold=TRUE)
    cx <- c(bx,923,1034,1148)
    for (i in 1:4)put(cx[i],408,c('Gene','GRCh37','GRCh38','Ratio')[i],.94,muted,TRUE,adj=as.numeric(i>1))
    examples <- c("T","KRT19","B2M","ITM2B","H3F3AP4")
    stopifnot(all(sapply(examples,function(s)sum(positive$symbol_ensembl87==s,na.rm=TRUE))==1L))
    z <- positive[match(examples,positive$symbol_ensembl87),]
    for(j in 1:5){
        y <- 408-39*j
        segments(bx,y+20,1149,y+20,col='#d7e0e4',lwd=.9)
        line <- c(if(j==1)'TBXT (T)' else z$symbol_ensembl87[j],fmt(z$mean_tpm37[j]),fmt(z$mean_tpm38[j]),sprintf('%.2fx',z$ratio_of_means_38_over_37[j]))
        for(i in 1:4) put(cx[i],y,line[i],.98,if(i==4 && j>3)colors[z$twofold_direction[j]] else ink,i==1||i==4,as.numeric(i>1))
    }
    put(bx,162,'Ratios divide GRCh38 mean TPM by GRCh37 mean TPM.',.89,muted)
    put(bx,133,'All 576 twofold differences involved a change in gene length.',.89,muted)
    put(50,29,'The plot shows 32,313 genes with positive means. It omits 3,010 genes at zero in every tumor. Axes use log10(TPM + 0.01) with labels in TPM.',.84,muted)
}
png(file.path(dest,"mean_tpm.png"),width=1800,height=1200,res=108,type='cairo',pointsize=15)
mkplot()
invisible(dev.off())
pdf(file.path(dest,'mean_tpm.pdf'),width=1200/72,height=800/72,pointsize=15,useDingbats=FALSE)
mkplot()
invisible(dev.off())
