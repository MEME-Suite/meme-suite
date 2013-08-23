package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.data.SequenceSource;
import au.edu.uq.imb.memesuite.data.SequenceStats;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
import au.edu.uq.imb.memesuite.db.SequenceFile;
import au.edu.uq.imb.memesuite.io.fasta.FastaException;
import au.edu.uq.imb.memesuite.io.fasta.FastaParser;
import au.edu.uq.imb.memesuite.servlet.util.helper.FeedbackFastaWriter;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;

import javax.servlet.ServletException;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.Part;
import java.io.*;
import java.sql.SQLException;
import java.util.EnumSet;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;

/**
 * TODO input description
 */
public class ComponentSequences {
  private HTMLTemplate tmplSequences;
  private SequenceDBList db;
  private EnumSet<Alphabet> alphabets; //TODO pass to javascript somehow
  private String prefix;
  private String description; // for feedback
  private HTMLTemplate title;
  private HTMLTemplate subtitle;
  private String embedSeqs;
  private boolean loadDBs;
  private String registerFn;
  private DefaultOption defaultOption;

  /**
   * Enum of the initial selection state.
   */
  public static enum DefaultOption {
    TEXT,
    FILE,
    EMBED,
    DATABASE
  }

  /**
   * Get the text of a subtemplate or a default if it does not exist.
   * @param info the template containing the subtemplate.
   * @param name the name of the subtemplate.
   * @param defVal the default value to return if the subtemplate does not exist.
   * @return the text of a subtemplate or a specified default value.
   */
  private static String getText(HTMLTemplate info, String name, String defVal) {
    if (info.containsSubtemplate(name)) {
      return info.getSubtemplate(name).toString();
    } else {
      return defVal;
    }
  }

  /**
   * Get a subtemplate or a default if it does not exist.
   * @param info the template containing the subtemplate.
   * @param name the name of the subtemplate.
   * @param defVal the default template to return if the subtemplate does not exist.
   * @return the subtemplate or a specified default template.
   */
  private static HTMLTemplate getTemplate(HTMLTemplate info, String name, HTMLTemplate defVal) {
    if (info.containsSubtemplate(name)) {
      return info.getSubtemplate(name);
    } else {
      return defVal;
    }
  }

  /**
   * Get an enumeration of the alphabets listed in the "alphabets" subtemplate or
   * an enumeration containing all alphabets if the "alphabets" subtemplate is missing.
   * @param info the template containing the alphabets subtemplate.
   * @return the enumeration of alphabets listed in the "alphabets" subtemplate.
   * @throws ServletException if no alphabets are listed or if an unrecognised
   * alphabet is listed.
   */
  private static EnumSet<Alphabet> getAlphabets(HTMLTemplate info) throws ServletException {
    EnumSet<Alphabet> alphabets;
    if (info.containsSubtemplate("alphabets")) {
      alphabets = EnumSet.noneOf(Alphabet.class);
      String[] alphabetStrs = info.getSubtemplate("alphabets").getSource().split("\\s");
      try {
        for (String alphabetStr : alphabetStrs) {
          alphabets.add(Alphabet.valueOf(alphabetStr));
        }
      } catch (IllegalArgumentException e) {
        throw new ServletException("Unrecognised alphabet", e);
      }
      if (alphabets.isEmpty()) {
        throw new ServletException("No alphabets specified!");
      }
    } else {
      alphabets = EnumSet.allOf(Alphabet.class);
    }
    return alphabets;
  }

  /**
   * Determines what should be selected by default by checking the value of the
   * subtemplate named "default".
   * @param info the template which contains the subtemplate.
   * @return the default to be selected.
   * @throws ServletException if the value specified for the default is unrecognised.
   */
  private static DefaultOption getDefaultSelection(HTMLTemplate info) throws ServletException {
    DefaultOption defaultOption;
    if (info.containsSubtemplate("default")) {
      String defaultOptStr = info.getSubtemplate("default").getSource();
      try {
        defaultOption = DefaultOption.valueOf(defaultOptStr);
      } catch (IllegalArgumentException e) {
        throw new ServletException("Unable to parse the default selected option from the template.", e);
      }
    } else {
      defaultOption = DefaultOption.FILE;
    }
    return defaultOption;
  }

  public ComponentSequences(HTMLTemplateCache cache, HTMLTemplate info, SequenceDBList db) throws ServletException {
    this.db = db;
    tmplSequences = cache.loadAndCache("/WEB-INF/templates/component_sequences.tmpl");
    prefix = getText(info, "prefix", "sequences");
    description = getText(info, "description", "sequences");
    title = getTemplate(info, "title", null);
    subtitle = getTemplate(info, "subtitle", null);
    alphabets = getAlphabets(info);
    loadDBs = (db != null && info.containsSubtemplate("enable_db"));
    defaultOption = getDefaultSelection(info);
    embedSeqs = null;
    registerFn = "register_component";
  }

  public void setEmbed(String embedSeqs) {
    this.embedSeqs = embedSeqs;
    defaultOption = DefaultOption.EMBED;
  }

  public HTMLSub getComponent() {
    boolean selectFirstDB = false;
    HTMLSub sequences = tmplSequences.getSubtemplate("component").toSub();
    sequences.set("prefix", prefix);
    sequences.set("register_component", registerFn);
    if (title != null) sequences.set("title", title);
    if (subtitle != null) sequences.set("subtitle", subtitle);
    if (embedSeqs != null) {
      sequences.getSub("embed_section").set("prefix", prefix).set("data", embedSeqs);
    } else {
      sequences.empty("embed_option");
      sequences.empty("embed_section");
    }
    switch (defaultOption) {
      case TEXT:
        sequences.getSub("text_option").set("selected", "selected");
        break;
      case FILE:
        sequences.getSub("file_option").set("selected", "selected");
        break;
      case EMBED:
        if (embedSeqs != null) sequences.getSub("embed_option").set("selected", "selected");
        break;
      case DATABASE:
        selectFirstDB = true;
    }
    if (loadDBs && db != null) {
      HTMLTemplate cat_opt = tmplSequences.getSubtemplate("component").
          getSubtemplate("cat_options").getSubtemplate("cat_option");
      CategoryTemplate categories = new CategoryTemplate(db, cat_opt, selectFirstDB);
      sequences.getSub("cat_options").set("cat_option", categories);
    } else {
      sequences.empty("cat_options");
      sequences.empty("db_section");
    }
    return sequences;
  }

  public HTMLSub getHelp() {
    return tmplSequences.getSubtemplate("help").toSub();
  }

  private boolean checkSpec(SequenceSpec spec, SequenceStats stats, FeedbackHandler feedback) {
    boolean ok = true;
    if (spec.getMinSeqs() > stats.getSequenceCount()) {
      feedback.whine("Too few sequences for " + description);
      ok = false;
    } else if (spec.getMaxSeqs() != null && spec.getMaxSeqs() < stats.getSequenceCount()) {
      feedback.whine("Too many sequences for " + description);
      ok = false;
    }
    if (spec.getMinLen() > stats.getMinLength()) {
      feedback.whine(
          "There are one or more sequences that are too short in the "
          + description);
      ok = false;
    }
    if (spec.getMaxLen() != null && spec.getMaxLen() < stats.getMaxLength()) {
      feedback.whine(
          "There are one or more sequences that are too long in the "
          + description);
      ok = false;
    }
    if (spec.getMaxTotal() != null && spec.getMaxTotal() < stats.getTotalLength()) {
      feedback.whine(
          "The combined length of all the sequences is to long in the "
          + description);
      ok = false;
    }
    if (!spec.isAllowedAlphabet(stats.guessAlphabet())) {
      feedback.whine(
          "The alphabet of the sequences seems to be " +
          stats.guessAlphabet() + " but it is not one of the allowed alphabets");
      ok = false;
    }
    return ok;
  }

  /**
   * Sequences come from 3 sources.
   * They can be typed, uploaded or be a pre-existing database.
   * Typed sequences and uploaded sequences need to be preprocessed to calculate
   * statistics and to ensure they are valid.
   *
   * So what should happen if...
   * 1) An expected field is missing
   *    throw an exception and stop processing the request
   * 2) Sequences have not been sent
   *    whine complaining about the missing sequences
   *    return null
   * 3) Sequences contain a syntax error
   *    whine complaining about the syntax error
   *    return null
   * 4) Sequences violate some constraint
   *    whine complaining about the failed constraint
   *    return null
   * 5) Sequences are valid, pass all constraints
   *    return a sequence source
   *
   *
   * @param specification specifies what the output file should look like.
   * @param name manages the name of user supplied sequences and avoids clashes.
   * @param request all the information sent to the webserver.
   * @param feedback an interface for providing error messages to the user.
   * @return a sequence source and return null when a source is not available.
   * @throws ServletException if request details are incorrect (like missing form fields).
   * @throws IOException if storing a parsed version of the sequences to file fails.
   */
  public SequenceSource getSequences(SequenceSpec specification,
      FileCoord.Name name,
      HttpServletRequest request, FeedbackHandler feedback) throws ServletException, IOException {
    String source = paramRequire(request, prefix + "_source");
    if (source.equals("text") || source.equals("file") || source.equals("embed")) {
      // get the reader from the part and use the file name if possible
      Part part = request.getPart(prefix + "_" + source);
      if (part == null || part.getSize() == 0) {
        feedback.whine("No " + description + " provided.");
        return null; // no sequences submitted
      }
      if (source.equals("file")) name.setOriginalName(getPartFilename(part));
      SequenceStats statistics = null;
      InputStream in = null;
      File file = null;
      OutputStream out = null;
      boolean success = false;
      try {
        in  = new BufferedInputStream(part.getInputStream());
        file = File.createTempFile("uploaded_sequences_", ".fa");
        out = new BufferedOutputStream(new FileOutputStream(file));
        FeedbackFastaWriter handler = new FeedbackFastaWriter(feedback, description, out);
        FastaParser.parse(in, handler);
        try {out.close();} finally {out = null;}
        try {in.close();} finally {in = null;}
        // check the statistics
        statistics = handler.getStatsRecorder();
        success = checkSpec(specification, statistics, feedback);
      } catch (FastaException e) {
        // ignore
      } finally {
        closeQuietly(in);
        closeQuietly(out);
        if (file != null && !success) {
          if (!file.delete()) file.deleteOnExit();
        }
      }
      if (success) return new SequenceDataSource(file, name, statistics);
      return null;
    } else { // database
      long listingId, edition;
      EnumSet<Alphabet> alphabets = specification.getAllowedAlphabets();
      Alphabet alphabet;
      if (alphabets.size() != 1) {
        throw new ServletException("Expected only one allowed alphabet!");
      }
      alphabet = alphabets.iterator().next();
      try {
        listingId = Long.parseLong(paramRequire(request, prefix + "_db_listing"), 10);
      } catch (NumberFormatException e) {
        throw new ServletException("Expected the listing ID to be a number", e);
      }
      try {
        edition = Long.parseLong(paramRequire(request, prefix + "_db_version"), 10);
      } catch (NumberFormatException e) {
        throw new ServletException("Expected the version ID to be a number", e);
      }
      // now get a sequence database that matches the listing, version and alphabet
      SequenceFile dbFile;
      try {
        dbFile = db.getSequenceFile(listingId, edition, alphabet);
      } catch (SQLException e) {
        throw new ServletException(e);
      }
      if (dbFile == null) {
        feedback.whine("There is no " + alphabet + " variant of that database for the " + description);
      }
      return dbFile;
    }
  }
}
