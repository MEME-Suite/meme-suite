package au.edu.uq.imb.memesuite.data;

import au.edu.uq.imb.memesuite.db.*;
import au.edu.uq.imb.memesuite.util.FileCoord;
import au.edu.uq.imb.memesuite.util.JsonWr;

import java.io.File;
import java.io.IOException;

/**
 * Information about a sequence database with statistics on the contained sequences.
 */
public class BedDataSource extends NamedFileDataSource implements SequenceInfo {
  private SequenceDB sequence;

  public BedDataSource(File file, FileCoord.Name name, SequenceDB sequence) {
    super(file, name);
    this.sequence = sequence;
  }

  public FileCoord.Name getBedFileName() {
    return name;
  }

  public String getListingName() {
    return sequence.getListingName();
  }

  public String getListingDescription() {
    return sequence.getListingDescription();
  }

  public long getId() {
    return sequence.getId();
  }

  public long getEdition() {
    return sequence.getEdition();
  }

  public String getVersion() {
    return sequence.getVersion();
  }

  public String getDescription() {
    return sequence.getDescription();
  }

  public String getSequenceName() {
    return sequence.getSequenceName();
  }

  public String getBackgroundName() {
    return sequence.getBackgroundName();
  }

  @Override
  public AlphStd guessAlphabet() {
    return sequence.guessAlphabet();
  }

  @Override
  public boolean checkAlphabet(Alph alph) {
    return sequence.checkAlphabet(alph);
  }

  @Override
  public long getSequenceCount() {
    return sequence.getSequenceCount();
  }

  @Override
  public long getTotalLength() {
    return sequence.getTotalLength();
  }

  @Override
  public long getMinLength() {
    return sequence.getMinLength();
  }

  @Override
  public long getMaxLength() {
    return sequence.getMaxLength();
  }

  @Override
  public double getAverageLength() {
    return sequence.getAverageLength();
  }

  @Override
  public double getStandardDeviationLength() {
    return sequence.getStandardDeviationLength();
  }

  public int getPriorCount() {
    return sequence.getPriorCount();
  }

  @Override
  public void outputJson(JsonWr out) throws IOException {
    out.startObject();
    out.property("source", "file");
    out.property("bedfile_name", getOriginalName());
    out.property("db_name", sequence.getListingName());
    out.property("db_description", sequence.getListingDescription());
    out.property("alphabet", guessAlphabet().name());
    out.property("count", getSequenceCount());
    out.property("min", getMinLength());
    out.property("max", getMaxLength());
    out.property("avg", getAverageLength());
    out.property("total", getTotalLength());
    out.endObject();
  }
}
