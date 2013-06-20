package au.edu.uq.imb.memesuite.db;


public class Listing {
  private long id;
  private String name;
  private String description;

  public Listing(long id, String name, String description) {
    this.id = id;
    this.name = name;
    this.description = description;
  }

  public long getID() {
    return this.id;  
  }

  public String getName() {
    return this.name;
  }

  public String getDescription() {
    return this.description;
  }
}
