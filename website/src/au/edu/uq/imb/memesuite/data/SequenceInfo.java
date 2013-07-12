package au.edu.uq.imb.memesuite.data;

/**
 * TODO input description
 */
public interface SequenceInfo {
  long getSequenceCount();
  long getTotalLength();
  long getMinLength();
  long getMaxLength();
  double getAverageLength();
  double getStandardDeviationLength();
}
