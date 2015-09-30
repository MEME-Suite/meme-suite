package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.util.FileCoord;
import au.edu.uq.imb.memesuite.util.JsonWr;

import java.io.File;
import java.io.IOException;

public class PsmDataSource extends NamedFileDataSource {
  private String field;
  private String type;
  private Double threshold;

  public PsmDataSource(File file, FileCoord.Name name, String field, String type, Double threshold) {
    super(file, name);
    this.field = field;
    this.type = type;
    this.threshold = threshold;
  }

  public boolean hasFilter() {
    return field != null && type != null && threshold != null;
  }

  public String getField() {
    return field;
  }

  public String getType() {
    return type;
  }

  public Double getThreshold() {
    return threshold;
  }

  @Override
  public void outputJson(JsonWr out) throws IOException {
    out.startObject();
    out.property("safe-file", getName());
    out.property("orig-file", getOriginalName());
    if (hasFilter()) {
      out.property("filter-field", getField());
      out.property("filter-type", getType());
      out.property("filter-thresh", getThreshold());
    }
    out.endObject();
  }
}
