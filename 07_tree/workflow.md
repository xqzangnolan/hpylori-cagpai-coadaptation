## Phylogenetic tree of 20 representative strains based on 30 TOP1 SNPs

One representative SNP was selected from each of 30 genomic units, comprising 10 merged blocks and 20 unmerged gene or intergenic regions. The corresponding 30 columns were extracted from the 165-SNP alignment of the 20 representative strains, in the order listed in `EU5707_each10block_TOP1_30SNP_list.txt`.

The resulting nucleotide alignment was used to infer a phylogenetic tree with FastTree v2.1.11 under the GTR model.

```bash
FastTree -gtr -nt 20HP_selectedTOP1_30SNP.fasta > 20HP_selectedTOP1_30SNP.rebuilt.nwk
```

### Files

- `20HP_selectedTOP1_30SNP.fasta` contains the 20-strain, 30-site alignment used for tree inference.
- `EU5707_each10block_TOP1_30SNP_list.txt` lists the 26695 reference coordinates in alignment-column order.
- `20HP_selectedTOP1_30SNP.nwk` contains the original FastTree output in Newick format. The command above writes the rebuilt tree to a separate file.
