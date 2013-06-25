package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletException;
import java.util.EnumSet;
import java.util.logging.Logger;

/**
 * TODO input description
 */
public class InputSequences {
  private HTMLTemplate tmplInputSequences;
  private SequenceDBList db;
  private EnumSet<Alphabet> alphabets;
  private String title;
  private String subtitle;
  private String embedSeqs;
  private boolean loadDBs;
  private DefaultOption defaultOption;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.input.sequence");

  public static enum DefaultOption {
    TEXT,
    FILE,
    EMBED,
    DATABASE
  }

  public InputSequences(HTMLTemplateCache cache, SequenceDBList db) throws ServletException{
    this.db = db;
    tmplInputSequences = cache.loadAndCache("/WEB-INF/templates/input_sequences.tmpl");
    alphabets = EnumSet.allOf(Alphabet.class);
    title = null;
    subtitle = null;
    embedSeqs = null;
    loadDBs = (db != null);
    defaultOption = DefaultOption.FILE;
  }

  public InputSequences(HTMLTemplateCache cache) throws ServletException {
    this(cache, null);
  }

  public InputSequences setAlphabets(EnumSet<Alphabet> alphabets) {
    if (alphabets.isEmpty()) throw new IllegalArgumentException("Expected at least one allowed alphabet");
    this.alphabets = alphabets;
    return this;
  }

  public InputSequences setTitle(String title, String subtitle) {
    this.title = title;
    return this;
  }

  public InputSequences setSubtitle(String subtitle) {
    this.subtitle = subtitle;
    return this;
  }

  public InputSequences setEmbed(String embedSeqs) {
    this.embedSeqs = embedSeqs;
    defaultOption = DefaultOption.EMBED;
    return this;
  }

  public InputSequences enableDBs(boolean enable) {
    this.loadDBs = enable;
    return this;
  }

  public InputSequences setDefaultOption(DefaultOption defaultOption) {
    this.defaultOption = defaultOption;
    return this;
  }

  public InputSequences defaultToText() {
    this.defaultOption = DefaultOption.TEXT;
    return this;
  }

  public InputSequences defaultToFile() {
    this.defaultOption = DefaultOption.FILE;
    return this;
  }

  public InputSequences defaultToEmbed() {
    this.defaultOption = DefaultOption.EMBED;
    return this;
  }

  public InputSequences defaultToDatabase() {
    this.defaultOption = DefaultOption.DATABASE;
    return this;
  }

  public HTMLSub getInput(String prefix) {
    boolean selectFirstDB = false;
    HTMLSub sequences = tmplInputSequences.getSubtemplate("input").toSub();
    sequences.set("prefix", prefix);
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
      HTMLTemplate cat_opt = tmplInputSequences.getSubtemplate("input").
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
    return tmplInputSequences.getSubtemplate("help").toSub();
  }
}
