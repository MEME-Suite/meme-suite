package au.edu.uq.imb.memesuite.db;

import java.util.Collections;
import java.util.List;

/**
 * A gomo database entry.
 */
public class GomoDB {
  private long listingId;
  private String name;
  private String description;
  private int promoterStart;
  private int promoterStop;
  private String goMapFileName;
  private String sequenceFileName;
  private String backgroundFileName;
  private List<GomoDBSecondary> secondaries;

  public GomoDB(long listingId, String name, String description,
      int promoterStart, int promoterStop,
      String goMapFileName, String sequenceFileName, String backgroundFileName,
      List<GomoDBSecondary> secondaries) {
    this.listingId = listingId;
    this.name = name;
    this.description = description;
    this.promoterStart = promoterStart;
    this.promoterStop = promoterStop;
    this.goMapFileName = goMapFileName;
    this.sequenceFileName = sequenceFileName;
    this.backgroundFileName = backgroundFileName;
    this.secondaries = Collections.unmodifiableList(secondaries);
  }

  public long getListingId() {
    return listingId;
  }

  public String getName() {
    return name;
  }

  public String getDescription() {
    return description;
  }

  public int getPromoterStart() {
    return promoterStart;
  }

  public int getPromoterStop() {
    return promoterStop;
  }

  public String getGoMapFileName() {
    return goMapFileName;
  }

  public String getSequenceFileName() {
    return sequenceFileName;
  }

  public String getBackgroundFileName() {
    return backgroundFileName;
  }

  public List<GomoDBSecondary> getSecondaries() {
    return secondaries;
  }
}
