package au.edu.uq.imb.memesuite;

public class MotifStat {
  private Alphabet alphabet;
  private int motifCount;
  private int totalCols;
  private int minCols;
  private int maxCols;
  private double avgCols;
  private double stdDCols;

  public MotifStat(Alphabet alphabet, int motifCount, int totalCols,
      int minCols, int maxCols, double avgCols, double stdDCols) {
    this.alphabet = alphabet;
    this.motifCount = motifCount;
    this.totalCols = totalCols;
    this.minCols = minCols;
    this.maxCols = maxCols;
    this.avgCols = avgCols;
    this.stdDCols = stdDCols;
  }

  public Alphabet getAlphabet() {
    return this.alphabet;
  }

  public int getMotifCount() {
    return this.motifCount;
  }

  public int getTotalCols() {
    return this.totalCols;
  }

  public int getMinCols() {
    return this.minCols;
  }

  public int getMaxCols() {
    return this.maxCols;
  }

  public double getAverageCols() {
    return this.avgCols;
  }

  public double getStandardDeviationCols() {
    return this.stdDCols;
  }

  public String toString() {
    return "MotifStat[ Alphabet:" + this.alphabet + 
      ", Count:" + this.motifCount + ", Min-Columns:" + this.minCols + 
      ", Max-Columns:" + this.maxCols + ", Average-Columns:" + this.avgCols + " ]";
  }
}
