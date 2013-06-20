package au.edu.uq.imb.memesuite.db;

import java.util.List;
import java.util.ArrayList;
import java.util.Collections;

public class MotifListing {
  private String name;
  private String description;
  private List<MotifListingFile> files;

  public MotifListing(String name, String description, List<MotifListingFile> files) {
    this.name = name;
    this.description = description;
    this.files = Collections.unmodifiableList(new ArrayList<MotifListingFile>(files));
  }

  public String getName() {
    return this.name;
  }

  public String getDescription() {
    return this.description;
  }

  public List<MotifListingFile> getMotifFiles() {
    return this.files;
  }
}

