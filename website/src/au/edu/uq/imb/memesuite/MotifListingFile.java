package au.edu.uq.imb.memesuite;

public class MotifListingFile extends MotifStat {
  private long id;
  private String fileName;

  public MotifListingFile(long id, String fileName, 
      Alphabet alphabet, int motifCount, int totalCols,
      int minCols, int maxCols, double avgCols, double stdDCols) {
    super(alphabet, motifCount, totalCols, minCols, maxCols, avgCols, stdDCols);
    this.id = id;
    this.fileName = fileName;
  }

  public long getID() {
    return this.id;
  }

  public String getFileName() {
    return this.fileName;
  }
}
