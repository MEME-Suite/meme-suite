package au.edu.uq.imb.memesuite.db;

import au.edu.uq.imb.memesuite.data.Alphabet;

import java.util.*;

/**
 * TODO input description
 */
public class SequenceVersion {
  private EnumMap<Alphabet,SequenceFile> sequenceFileMap;
  private long edition;
  private String version;

  public SequenceVersion(long edition, String version, Collection<SequenceFile> sequenceFiles) {
    this.sequenceFileMap = new EnumMap<Alphabet, SequenceFile>(Alphabet.class);
    this.edition = edition;
    this.version = version;
    for (SequenceFile file : sequenceFiles) {
      sequenceFileMap.put(file.guessAlphabet(), file);
    }
  }

  public Set<Alphabet> getAlphabets() {
    return sequenceFileMap.keySet();
  }

  public long getEdition() {
    return edition;
  }

  public String getVersion() {
    return version;
  }

  public SequenceFile getSequenceFile(Alphabet alphabet) {
    return sequenceFileMap.get(alphabet);
  }


}
