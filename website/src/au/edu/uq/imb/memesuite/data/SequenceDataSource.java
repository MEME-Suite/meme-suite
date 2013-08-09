package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.File;

/**
 * This class describes a sequence file as a data source
 */
public class SequenceDataSource extends NamedFileDataSource implements SequenceSource {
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

  @Override
  public Alphabet guessAlphabet() {
    return this.stats.guessAlphabet();
  }

  @Override
  public long getSequenceCount() {
    return this.stats.getSequenceCount();
  }

  @Override
  public long getTotalLength() {
    return this.stats.getTotalLength();
  }

  @Override
  public long getMinLength() {
    return this.stats.getMinLength();
  }

  @Override
  public long getMaxLength() {
    return this.stats.getMaxLength();
  }

  @Override
  public double getAverageLength() {
    return this.stats.getAverageLength();
  }

  @Override
  public double getStandardDeviationLength() {
    return this.stats.getStandardDeviationLength();
  }

  @Override
  public boolean isDatabase() {
    return false;
  }
}
