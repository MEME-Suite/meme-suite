package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.util.FileCoord;
import au.edu.uq.imb.memesuite.util.JsonWr;

import java.io.File;
import java.io.IOException;

/**
 * TODO input description
 */
public class MotifDataSource extends NamedFileDataSource implements MotifInfo {
  private MotifStats statistics;

  public MotifDataSource(File file, FileCoord.Name name, MotifStats statistics,
      String shortDescription, String longDescription) {
    super(file, name, shortDescription, longDescription);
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

  @Override
  public void outputJson(JsonWr out) throws IOException {
    out.startObject();
    out.property("type", "motif");
    out.property("name", getShortDescription());
    out.property("description", getLongDescription());
    if (getOriginalName() != null) {
      out.property("source", "file");
      out.property("safe-file", getName());
      out.property("orig-file", getOriginalName());
    } else {
      out.property("source", "text");
    }
    out.property("alphabet", getAlphabet().name());
    out.property("count", getMotifCount());
    out.property("min", getMinCols());
    out.property("max", getMaxCols());
    out.property("avg", getAverageCols());
    out.property("total", getTotalCols());
    out.endObject();
  }
}
