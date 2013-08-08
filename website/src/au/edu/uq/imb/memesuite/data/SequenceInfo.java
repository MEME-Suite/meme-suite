package au.edu.uq.imb.memesuite.data;

/**
 * TODO input description
 */
public interface SequenceInfo {
  public long getSequenceCount();
  public long getTotalLength();
  public long getMinLength();
  public long getMaxLength();
  public double getAverageLength();
  public double getStandardDeviationLength();
}
