package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.SequenceSource;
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
import java.nio.charset.MalformedInputException;
import java.sql.SQLException;
import java.util.EnumSet;
import java.util.logging.Logger;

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

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.component.sequence");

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

  private SequenceSource parseFasta(SequenceSpec specification,
      FileCoord.Name name, Reader reader, FeedbackHandler feedback)
      throws ServletException, IOException {
    File sequencesFile = null;
    Writer writer = null;
    try {
      // read the sequences
      sequencesFile = File.createTempFile("uploaded_sequences_", ".fa");
      writer = new BufferedWriter(new OutputStreamWriter(
          new FileOutputStream(sequencesFile), "UTF-8"));
      FeedbackFastaWriter handler = new FeedbackFastaWriter(
          feedback, description, writer, 100, 0, 0, specification.isWeightable(), stats);
      try {
        FastaParser.parse(reader, handler);
      } catch (MalformedInputException e) {
        feedback.whine("Bad encoding in the " + description + ": found byte sequence that is not valid UTF-8");
      } catch (FastaException e) {
        feedback.whine("FASTA format error in the " + description + ": " + e.getMessage());
      }

    } finally {

    }
    return null;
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
   * 2) Sequences have not been sent but they are required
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
  public SequenceSource process(SequenceSpec specification, FileCoord.Name name,
      HttpServletRequest request, FeedbackHandler feedback) throws ServletException, IOException {
    Reader reader;
    String source = paramRequire(request, prefix + "_source");
    if (source.equals("text")) {
      String typedSequences = paramRequire(request, prefix + "_text");
      if (typedSequences.length() == 0) {
        if (specification.isRequired()) {
          feedback.whine("No " + description + " provided.");
        }
        return null; // no sequences submitted
      }
      return parseFasta(specification, name, new StringReader(typedSequences), feedback);
    } else if (source.equals("file")) {
      // get the reader from the file part and use the file name if possible
      Part filePart = request.getPart(prefix + "_file");
      if (filePart == null || filePart.getSize() == 0) {
        if (specification.isRequired()) {
          feedback.whine("No " + description + " provided.");
        }
        return null; // no sequences submitted
      }
      name.setOriginalName(getPartFilename(filePart));
      return parseFasta(specification, name, new BufferedReader(
          new InputStreamReader(filePart.getInputStream(), "UTF-8")), feedback);
    } else if (source.equals("embed")) {
      String embeddedSequences = paramRequire(request, prefix + "_embed");
      if (embeddedSequences.length() == 0) {
        if (specification.isRequired()) {
          feedback.whine("No " + description + " provided.");
        }
        return null; //no sequences submitted
      }
      return parseFasta(specification, name, new StringReader(embeddedSequences), feedback);
    } else { // database
      long listingId, edition;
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
      SequenceFile dbFile = null;
      try {
        dbFile = db.getSequenceFile(listingId, edition, alphabet);
      } catch (SQLException e) {
        throw new ServletException(e);
      }
      if (dbFile == null) {
        feedback.whine("There is no " + alphabet + " variant of that database");
      }
      return dbFile;
    }
  }
}
