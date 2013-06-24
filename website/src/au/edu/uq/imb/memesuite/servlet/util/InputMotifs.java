package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.db.Category;
import au.edu.uq.imb.memesuite.db.DBList;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletException;
import java.util.EnumSet;
import java.util.logging.Level;
import java.util.logging.Logger;

public class InputMotifs {
  private HTMLTemplate tmplInputMotifs;
  private MotifDBList db;
  private EnumSet<Alphabet> alphabets;
  private String title;
  private String subtitle;
  private String textMotifs;
  private boolean loadDBs;
  private DefaultOption defaultOption;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.input.motif");

  public static enum DefaultOption {
    TEXT,
    FILE,
    EMBED,
    DATABASE
  }

  public InputMotifs(HTMLTemplateCache cache, MotifDBList db) throws ServletException {
    this.db = db;
    tmplInputMotifs = cache.loadAndCache("/WEB-INF/templates/input_motifs.tmpl");
    alphabets = EnumSet.allOf(Alphabet.class);
    defaultOption = DefaultOption.TEXT;
    title = null;
    subtitle = null;
    textMotifs = null;
    loadDBs = true;
  }

  public InputMotifs setAlphabets(EnumSet<Alphabet> alphabets) {
    if (alphabets.isEmpty()) throw new IllegalArgumentException("Expected at least one allowed alphabet");
    this.alphabets = alphabets;
    return this;
  }

  public InputMotifs setTitle(String title, String subtitle) {
    this.title = title;
    return this;
  }

  public InputMotifs setSubtitle(String subtitle) {
    this.subtitle = subtitle;
    return this;
  }

  public InputMotifs setEmbed(String textMotifs) {
    this.textMotifs = textMotifs;
    defaultOption = DefaultOption.EMBED;
    return this;
  }

  public InputMotifs enableDBs(boolean enable) {
    this.loadDBs = enable;
    return this;
  }

  public InputMotifs setDefaultOption(DefaultOption defaultOption) {
    this.defaultOption = defaultOption;
    return this;
  }

  public InputMotifs defaultToText() {
    this.defaultOption = DefaultOption.TEXT;
    return this;
  }

  public InputMotifs defaultToFile() {
    this.defaultOption = DefaultOption.FILE;
    return this;
  }

  public InputMotifs defaultToEmbed() {
    this.defaultOption = DefaultOption.EMBED;
    return this;
  }

  public InputMotifs defaultToDatabase() {
    this.defaultOption = DefaultOption.DATABASE;
    return this;
  }

  protected Long getCategoryId() {
    DBList.CategoryView categoryView = db.getCategories();
    Category category = null;
    if (categoryView.hasNext()) category = categoryView.next();
    categoryView.close();
    if (category != null) {
      logger.log(Level.INFO, "Found motif category \"" + category.getName() + "\"");
      return category.getID();
    } else {
      logger.log(Level.WARNING, "Unable to find a category in the motif database.");
      return null;
    }
  }

  public HTMLSub getInput(String prefix) {
    boolean selectFirstDB = false;
    HTMLSub motifs = tmplInputMotifs.getSubtemplate("input").toSub();
    motifs.set("prefix", prefix);
    if (title != null) motifs.set("title", title);
    if (subtitle != null) motifs.set("subtitle", subtitle);
    if (!alphabets.contains(Alphabet.DNA) && !alphabets.contains(Alphabet.RNA)) {
      motifs.empty("alphabet_dna_option");
    }
    if (!alphabets.contains(Alphabet.PROTEIN)) {
      motifs.empty("alphabet_protein_option");
    }
    if (textMotifs != null) {
      motifs.getSub("embed_section").set("prefix", prefix).set("data", textMotifs);
    } else {
      motifs.empty("embed_option");
      motifs.empty("embed_section");
    }
    switch (defaultOption) {
      case TEXT:
        motifs.getSub("text_option").set("selected", "selected");
        break;
      case FILE:
        motifs.getSub("file_option").set("selected", "selected");
        break;
      case EMBED:
        if (textMotifs != null) motifs.getSub("embed_option").set("selected", "selected");
        break;
      case DATABASE:
        selectFirstDB = true;
    }
    Long categoryId = getCategoryId();
    if (loadDBs && categoryId != null) {
      HTMLTemplate db_opt = tmplInputMotifs.getSubtemplate("input").
          getSubtemplate("db_options").getSubtemplate("db_option");
      ListingTemplate listings = new ListingTemplate(db, db_opt, selectFirstDB,
          categoryId, false, alphabets);
      motifs.getSub("db_options").set("db_option", listings);
    } else {
      motifs.empty("db_options");
    }
    return motifs;
  }

  public HTMLSub getHelp() {
    return this.tmplInputMotifs.getSubtemplate("help").toSub();
  }

}
