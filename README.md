# pacbio-variant-calling
Map PACBIO hifi long reads on a genome assembly with Minimap2 and call variants with bcftools mpileup

TODO 

- add SV (variant structuraux) (tools: svim, sniffles, cuteSV, deBreak ?)
- genemap changer le repertoire de output
- montrer le multimapping pour voir la diff avec le mapq
- rajouter sur le fichier sample.tsv le fait de pouvoir mettre le nom de l'haplotype primaire pour evitez de lancer une espèce par espèces comme ça on peut lancer le jobs sur plusieur espèces en meme temps.
- rectifié les paths et les fichiers temporaires (vraiment important certain font 60 gb mini) (.bam)
- peut être commencer a effectué des tests pour savoir que chaque fichier est bien formaté etc
- changer le sample.tsv, le profil/slurm/config.yaml etc
- mettre en marche une boucle pour pouvoir lancer plusieurs genome en meme temps
- remplir le readme
- 
