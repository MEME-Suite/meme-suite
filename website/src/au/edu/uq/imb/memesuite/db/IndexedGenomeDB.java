package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.util.JsonWr;

import java.io.IOException;
import java.util.Collections;
import java.util.List;

/**
 * A BED indexed genome database entry.
 */
public class IndexedGenomeDB implements JsonWr.JsonValue {
  private long listingId;
  private String name;
  private String description;
  private String genome_release;

  public IndexedGenomeDB(
    long listingId,
    String name,
    String description,
    String genome_release
  ) {
    this.listingId = listingId;
    this.name = name;
    this.description = description;
    this.genome_release = genome_release;
  }

  public long getListingId() {
    return listingId;
  }
  public String getName() {
    return name;
  }
  public String getDescription() {
    return description;
  }
  public String getGenomeRelease() {
    return genome_release;
  }

  @Override
  public void outputJson(JsonWr out) throws IOException {
    out.startObject();
    out.property("name", getName());
    out.property("description", getDescription());
    out.property("genome_release", getGenomeRelease());
    out.endObject();
  }
}
