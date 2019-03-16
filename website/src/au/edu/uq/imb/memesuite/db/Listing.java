package au.edu.uq.imb.memesuite.db;


import au.edu.uq.imb.memesuite.data.AlphStd;

import java.util.EnumSet;

public class Listing {
  private long id;
  private String name;
  private String description;
  private EnumSet<AlphStd> alphabets;
  private boolean priors;
  private String genome_release;
  private String tissues;
  private String histone_names;
  private String max_link_distances;
  private String rna_source;

  public Listing(long id, String name, String description, EnumSet<AlphStd> alphabets, boolean priors, 
    String genome_release, String tissues, String histone_names, String max_link_distances, 
    String rna_source) {
    this.id = id;
    this.name = name;
    this.description = description;
    this.alphabets = alphabets;
    this.priors = priors;
    this.genome_release = genome_release;
    this.tissues = tissues;
    this.histone_names = histone_names;
    this.max_link_distances = max_link_distances;
    this.rna_source = rna_source;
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

  public EnumSet<AlphStd> getAlphabets() {
    return this.alphabets;
  }

  public boolean hasPriors() {
    return priors;
  }

  public String getGenomeRelease() {
    return this.genome_release;
  }

  public String getTissues() {
    return this.tissues;
  }

  public String getHistoneNames() {
    return this.histone_names;
  }

  public String getMaxLinkDistances() {
    return this.max_link_distances;
  }

  public String getRnaSource() {
    return this.rna_source;
  }

}
