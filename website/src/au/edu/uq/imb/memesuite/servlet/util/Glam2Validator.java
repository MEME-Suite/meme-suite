package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.MotifStats;
import au.edu.uq.imb.memesuite.io.html.HDataHandlerAdapter;
import au.edu.uq.imb.memesuite.io.html.HDataParser;

import java.io.IOException;
import java.io.InputStream;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

/**
 * Validates a GLAM2 motif, like the MotifValidator
 */
public class Glam2Validator {
  protected Glam2Validator() {

  }

  public static MotifStats validateAsHTML(InputStream in) throws IOException {
    HTMLGlam2Handler handler = new HTMLGlam2Handler();
    HDataParser.parse(in, handler);
    return handler.getStats();
  }

  protected static class HTMLGlam2Handler extends HDataHandlerAdapter {
    private MotifStats stats;
    private boolean error;

    private static final Pattern POS_INT = Pattern.compile("^\\d+$");
    private static final Pattern BOOL = Pattern.compile("^(?:1|0)$");
    private static final Pattern WORD = Pattern.compile("\\S+");
    private static final Pattern ALN = Pattern.compile("^aln(\\d+)$");
    private static final Pattern PSPM = Pattern.compile("^pspm(\\d+)$");

    public HTMLGlam2Handler() {
      this.stats = new MotifStats();
      this.error = false;
    }

    private boolean checkPosInt(String value, int minValue) {
      if (!POS_INT.matcher(value).matches()) {
        return true;
      }
      try {
        int iValue = Integer.parseInt(value, 10);
        if (iValue < minValue) return true;
      } catch (NumberFormatException e) {
        return true;
      }
      return false;
    }

    private boolean checkNum(String value, Double minValue, Double maxValue) {
      try {
        double dValue = Double.parseDouble(value);
        if (minValue != null && dValue < minValue) return true;
        if (maxValue != null && dValue > maxValue) return true;
      } catch (NumberFormatException e) {
        return true;
      }
      return false;
    }

    public void htmlHiddenData(String name, String value) {
      Matcher m;
      if (name.equals("-o")) { // output dir, no clobber
        error |= !WORD.matcher(value).find();
      } else if (name.equals("-O")) { // output dir, with clobber
        error |= !WORD.matcher(value).find();
      } else if (name.equals("-2")) { // search both strands
        error |= !value.equals("1");
      } else if (name.equals("-z")) { // min sequences in alignment
        error |= checkPosInt(value, 2);
      } else if (name.equals("-a")) { // min aligned columns
        error |= checkPosInt(value, 2);
      } else if (name.equals("-b")) { // max aligned columns
        error |= checkPosInt(value, 2);
      } else if (name.equals("-d")) { // specify a dirichlet mixture file
        error |= !WORD.matcher(value).find();
      } else if (name.equals("-D")) { // deletion pseudocount
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-E")) { // no-deletion pseudocount
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-I")) { // insertion pseudocount
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-J")) { // no-insertion pseudocount
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-q")) { // weight for generic versus sequence-set-specific residue abundances
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-r")) { // alignment runs
        error |= checkPosInt(value, 2);
      } else if (name.equals("-n")) { // iterations at best seen
        error |= checkPosInt(value, 2);
      } else if (name.equals("-w")) { // initial aligned cols
        error |= checkPosInt(value, 2);
      } else if (name.equals("-t")) { // initial temperature
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-c")) { // cooling factor
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-u")) { // min temperature
        error |= checkNum(value, 0.0, null);
      } else if (name.equals("-m")) { // col sample vs site sample decision probability
        error |= checkNum(value, 0.0, 1.0);
      } else if (name.equals("-x")) { // site sampling algorithm
        error |= (!(value.equals("0") || value.equals("1") || value.equals("2")));
      } else if (name.equals("-s")) { // random seed
        error |= checkNum(value, null, null);
      } else if (name.equals("-p")) { // print extra state info
        // I suspect from reading the code of glam2html that this will
        // consume the value of the next parameter as it's not listed
        // among the flags
        error |= !WORD.matcher(value).find();
      } else if (name.equals("-Q")) { // quiet
        error |= !value.equals("1");
      } else if (name.equals("address")) { // email address
        error |= !WORD.matcher(value).find();
      } else if (name.equals("address_verify")) { // verify email address
        error |= !WORD.matcher(value).find();
      } else if (name.equals("description")) { // description
        error |= value.isEmpty();
      } else if (name.equals("alphabet")) { // alphabet
        // can be n for DNA, p for PROTEIN or a file name, but we don't allow the file name!
        if (value.equals("n")) {
          stats.setAlphabet(Alphabet.DNA);
        } else if (value.equals("p")) {
          stats.setAlphabet(Alphabet.PROTEIN);
        } else {
          error = true;
        }
      } else if (name.equals("seq_file")) { // name of the sequence file
        error |= !WORD.matcher(value).find();
      } else if (name.equals("data")) { // embeded sequences
        error |= !WORD.matcher(value).find();
      } else if ((m = ALN.matcher(name)).matches()) {

      } else if ((m = PSPM.matcher(name)).matches()) {

      } else {
        // unknown option
        error = true;
      }
    }

    public MotifStats getStats() {
      return null;
    }
  }
}
