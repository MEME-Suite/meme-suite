package au.edu.uq.imb.memesuite.io.fasta;

public class FastaIndexEntry {

  public String chrom;
  public Integer length;

  public FastaIndexEntry(String chrom_, Integer length_) {
    chrom = chrom_;
    length = length_;
  }

}
