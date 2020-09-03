package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.db.*;
import au.edu.uq.imb.memesuite.util.FileCoord;
import au.edu.uq.imb.memesuite.util.JsonWr;

import java.io.File;
import java.io.IOException;

/**
 * Information about the BED file
 */
public class BedDataSource extends NamedFileDataSource {

  public BedDataSource(File file, FileCoord.Name name) {
    super(file, name);
  }

  public FileCoord.Name getBedFileName() {
    return name;
  }

  @Override
  public void outputJson(JsonWr out) throws IOException {
    out.startObject();
    out.property("source", "file");
    out.property("bedfile_name", getOriginalName());
    out.endObject();
  }
}
