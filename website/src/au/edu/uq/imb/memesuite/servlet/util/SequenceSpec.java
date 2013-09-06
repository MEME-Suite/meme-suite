package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;

import java.util.EnumSet;

public class SequenceSpec {
  private boolean required; // an empty file is not acceptable
  private boolean weightable; // allow weights, weights are only used by MEME
  private int minSeqs; // the minimum number of sequences
  private Long maxSeqs; // the maximum number of sequences or null if no maximum
  private int minLen; // the minimum length of a sequence
  private Long maxLen; // the maximum length of a sequence
  private Long maxTotal; // the maximum summed length of all sequences
  private EnumSet<Alphabet> allowedAlphabets; // the set of allowed alphabets

  public SequenceSpec(boolean required, boolean weightable, int minSeqs,
      Long maxSeqs, int minLen, Long maxLen, Long maxTotal,
      EnumSet<Alphabet> allowedAlphabets) {
    if (allowedAlphabets.isEmpty()) throw new IllegalArgumentException(
        "Required at least one allowed alphabet.");
    this.required = required;
    this.weightable = weightable;
    this.minSeqs = minSeqs;
    this.maxSeqs = maxSeqs;
    this.minLen = minLen;
    this.maxLen = maxLen;
    this.maxTotal = maxTotal;
    this.allowedAlphabets = EnumSet.copyOf(allowedAlphabets);
  }

  public SequenceSpec() {
    this(true, true, 1, null, 1, null, null, EnumSet.allOf(Alphabet.class));
  }

  public void setRequired(boolean required) {
    this.required = required;
  }

  public boolean isRequired() {
    return this.required;
  }

  public void setWeightable(boolean weightable) {
    this.weightable = weightable;
  }

  public boolean isWeightable() {
    return this.weightable;
  }

  public void setMinSeqs(int minSeqs) {
    this.minSeqs = minSeqs;
  }

  public int getMinSeqs() {
    return this.minSeqs;
  }

  public void setMaxSeqs(Long maxSeqs) {
    this.maxSeqs = maxSeqs;
  }

  public Long getMaxSeqs() {
    return this.maxSeqs;
  }

  public void setMinLen(int minLen) {
    this.minLen = minLen;
  }

  public int getMinLen() {
    return this.minLen;
  }

  public void setMaxLen(Long maxLen) {
    this.maxLen = maxLen;
  }

  public Long getMaxLen() {
    return this.maxLen;
  }

  public void setMaxTotal(Long maxTotal) {
    this.maxTotal = maxTotal;
  }

  public Long getMaxTotal() {
    return this.maxTotal;
  }

  public void setAllowedAlphabets(EnumSet<Alphabet> allowedAlphabets) {
    if (allowedAlphabets.isEmpty()) throw new IllegalArgumentException(
        "Required at least one allowed alphabet.");
    this.allowedAlphabets = EnumSet.copyOf(allowedAlphabets);
  }

  public EnumSet<Alphabet> getAllowedAlphabets() {
    return EnumSet.copyOf(this.allowedAlphabets);
  }

  public boolean isAllowedAlphabet(Alphabet alpha) {
    return this.allowedAlphabets.contains(alpha);
  }
}
