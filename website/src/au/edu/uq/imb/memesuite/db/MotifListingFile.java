package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.MotifStats;

public class MotifListingFile extends MotifStats {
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
