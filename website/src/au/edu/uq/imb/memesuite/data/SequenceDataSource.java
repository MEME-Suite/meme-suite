package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.File;

/**
 * This class describes a sequence file as a data source
 */
public class SequenceDataSource extends NamedFileDataSource {
  private SequenceStats stats;

  /**
   * Create a sequence data source from a file, the name of the file that the
   * submitter used and some basic information about the sequences in the file.
   */
  public SequenceDataSource(File file, FileCoord.Name name,
      SequenceStats stats) {
    super(file, name);
    this.stats = stats;
  }

  /**
   * Return the alphabet used by the sequences in the file.
   * @return The alphabet used by the sequences
   */
  public Alphabet getAlphabet() {
    return this.stats.guessAlphabet();
  }

  /**
   * Return the number of sequences in the file.
   * @return The number of sequences
   */
  public long getCount() {
    return this.stats.getSequenceCount();
  }

  /**
   * Return the total number of bases (nucleotides or peptides) in the file.
   * @return The total number of bases
   */
  public long getTotal() {
    return this.stats.getTotalLength();
  }

  /**
   * Return the length of the shortest sequence in the file.
   * @return The length of the shortest sequence
   */
  public long getMin() {
    return this.stats.getMinLength();
  }

  /**
   * Return the length of the longest sequence in the file.
   * @return The length of the longest sequence
   */
  public long getMax() {
    return this.stats.getMaxLength();
  }

  /**
   * Return the average sequence length
   * @return The average sequence length
   */
  public double getAverage() {
    return this.stats.getAverageLength();
  }

  /**
   * Return the standard deviation from the average length
   * @return The standard deviation from the average length
   */
  public double getStandardDeviation() {
    return this.stats.getStandardDeviationLength();
  }
}
