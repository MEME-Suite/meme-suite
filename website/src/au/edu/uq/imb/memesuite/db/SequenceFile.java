package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import au.edu.uq.imb.memesuite.data.SequenceSource;

/**
 * TODO input description
 */
public class SequenceFile implements SequenceSource {
  private long id;
  private long edition;
  private String version;
  private Alphabet alphabet;
  private String description;
  private String fileSeq;
  private String fileBg;
  private long sequenceCount;
  private long totalLen;
  private long minLen;
  private long maxLen;
  private double avgLen;
  private double stdDLen;

  public SequenceFile(long id, Alphabet alphabet, long edition, String version,
      String description, String fileSeq, String fileBg, long sequenceCount,
      long totalLen, long minLen, long maxLen, double avgLen, double stdDLen) {
    this.id = id;
    this.alphabet = alphabet;
    this.edition = edition;
    this.version = version;
    this.description = description;
    this.fileSeq = fileSeq;
    this.fileBg = fileBg;
    this.sequenceCount = sequenceCount;
    this.totalLen = totalLen;
    this.minLen = minLen;
    this.maxLen = maxLen;
    this.avgLen = avgLen;
    this.stdDLen = stdDLen;
  }

  public long getId() {
    return id;
  }

  public long getEdition() {
    return edition;
  }

  public String getVersion() {
    return version;
  }

  public Alphabet getAlphabet() {
    return alphabet;
  }

  public String getDescription() {
    return description;
  }

  public String getSequenceName() {
    return fileSeq;
  }

  public String getBackgroundName() {
    return fileBg;
  }

  @Override
  public long getSequenceCount() {
    return sequenceCount;
  }

  @Override
  public long getTotalLength() {
    return totalLen;
  }

  @Override
  public long getMinLength() {
    return minLen;
  }

  @Override
  public long getMaxLength() {
    return maxLen;
  }

  @Override
  public double getAverageLength() {
    return avgLen;
  }

  @Override
  public double getStandardDeviationLength() {
    return stdDLen;
  }

  @Override
  public boolean isDatabase() {
    return true;
  }
}
