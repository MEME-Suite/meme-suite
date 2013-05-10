package au.edu.uq.imb.memesuite;

public class MotifListingFile {
  private long id;
  private String fileName;
  private int motifCount;
  private int totalCols;
  private int minCols;
  private int maxCols;
  private double avgCols;
  private double stdDCols;

  public MotifListingFile(long id, String fileName, int motifCount, int totalCols,
      int minCols, int maxCols, double avgCols, double stdDCols) {
    this.id = id;
    this.fileName = fileName;
    this.motifCount = motifCount;
    this.totalCols = totalCols;
    this.minCols = minCols;
    this.maxCols = maxCols;
    this.avgCols = avgCols;
    this.stdDCols = stdDCols;
  }

  public long getID() {
    return this.id;
  }

  public String getFileName() {
    return this.fileName;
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

  public double getAvgCols() {
    return this.avgCols;
  }

  public double getStdDCols() {
    return this.stdDCols;
  }
}
