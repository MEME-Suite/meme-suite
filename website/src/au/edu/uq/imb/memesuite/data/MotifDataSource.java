package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.File;

/**
 * TODO input description
 */
public class MotifDataSource extends NamedFileDataSource implements MotifInfo {
  private MotifStats statistics;

  public MotifDataSource(File file, FileCoord.Name name, MotifStats statistics) {
    super(file, name);
    this.statistics = statistics;
  }

  @Override
  public Alphabet getAlphabet() {
    return statistics.getAlphabet();  // generated code
  }

  @Override
  public int getMotifCount() {
    return statistics.getMotifCount();  // generated code
  }

  @Override
  public int getTotalCols() {
    return statistics.getTotalCols();  // generated code
  }

  @Override
  public int getMinCols() {
    return statistics.getMinCols();  // generated code
  }

  @Override
  public int getMaxCols() {
    return statistics.getMaxCols();  // generated code
  }

  @Override
  public double getAverageCols() {
    return statistics.getAverageCols();  // generated code
  }

  @Override
  public double getStandardDeviationCols() {
    return statistics.getStandardDeviationCols();  // generated code
  }
}
