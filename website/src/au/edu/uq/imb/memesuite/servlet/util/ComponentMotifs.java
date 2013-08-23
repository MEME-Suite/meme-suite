package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.db.Category;
import au.edu.uq.imb.memesuite.db.DBList;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletException;
import javax.servlet.http.HttpServletRequest;
import java.util.EnumSet;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;

public class ComponentMotifs {
  private HTMLTemplate tmplMotifs;
  private MotifDBList db;
  private EnumSet<Alphabet> alphabets;
  private String prefix;
  private HTMLTemplate title;
  private HTMLTemplate subtitle;
  private String embedMotifs;
  private boolean loadDBs;
  private DefaultOption defaultOption;

  private static final Pattern DB_ID_PATTERN = Pattern.compile("^\\d+$");
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.component.motif");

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

  public ComponentMotifs(HTMLTemplateCache cache, HTMLTemplate info, MotifDBList db) throws ServletException {
    this.db = db;
    tmplMotifs = cache.loadAndCache("/WEB-INF/templates/component_motifs.tmpl");
    title = info.containsSubtemplate("title") ? info.getSubtemplate("title") : null;
    subtitle = info.containsSubtemplate("subtitle") ? info.getSubtemplate("subtitle") : null;
    if (info.containsSubtemplate("alphabets")) {
      String[] alphabetStrs = info.getSubtemplate("alphabets").getSource().split("\\s");
      alphabets = EnumSet.noneOf(Alphabet.class);
      for (String alphabetStr : alphabetStrs) {
        Alphabet alphabet;
        try {
          alphabet = Alphabet.valueOf(alphabetStr);
        } catch (IllegalArgumentException e) {
          throw new ServletException("Unable to parse the allowed alphabets from the template.", e);
        }
        alphabets.add(alphabet);
      }
      if (alphabets.isEmpty()) {
        throw new ServletException("No alphabets were allowed by the template.");
      }
    } else {
      alphabets = EnumSet.allOf(Alphabet.class);
    }
    loadDBs = (db != null && info.containsSubtemplate("enable_db"));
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
    embedMotifs = null;
  }

  protected Long getCategoryId() {
    DBList.View<Category> categoryView = db.getCategories();
    Category category = null;
    if (categoryView.hasNext()) category = categoryView.next();
    categoryView.close();
    if (category != null) {
      return category.getID();
    } else {
      logger.log(Level.WARNING, "Unable to find a category in the motif database.");
      return null;
    }
  }

  public HTMLSub getComponent() {
    boolean selectFirstDB = false;
    HTMLSub motifs = tmplMotifs.getSubtemplate("component").toSub();
    motifs.set("prefix", prefix);
    if (title != null) motifs.set("title", title);
    if (subtitle != null) motifs.set("subtitle", subtitle);
    if (!alphabets.contains(Alphabet.DNA) && !alphabets.contains(Alphabet.RNA)) {
      motifs.empty("alphabet_dna_option");
    }
    if (!alphabets.contains(Alphabet.PROTEIN)) {
      motifs.empty("alphabet_protein_option");
    }
    if (embedMotifs != null) {
      motifs.getSub("embed_section").set("prefix", prefix).set("data", embedMotifs);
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
        if (embedMotifs != null) motifs.getSub("embed_option").set("selected", "selected");
        break;
      case DATABASE:
        selectFirstDB = true;
    }
    Long categoryId;
    if (loadDBs && (categoryId = getCategoryId()) != null) {
      HTMLTemplate db_opt = tmplMotifs.getSubtemplate("component").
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
    return this.tmplMotifs.getSubtemplate("help").toSub();
  }

  public void getMotifs(HttpServletRequest request, FeedbackHandler feedback) throws ServletException {
    // determine the source
    String source = paramRequire(request, prefix + "_source");
    if (source.equals("text") || source.equals("file") || source.equals("embed")) {

    } else {
      Matcher m = DB_ID_PATTERN.matcher(source);
      if (!m.matches()) {
        throw new ServletException("Parameter " + prefix + "_source had a " +
            "value that did not match any of the allowed values.");
      }
      long dbId;
      try {
        dbId = Long.parseLong(source, 10);
      } catch (NumberFormatException e) {
        throw new ServletException(e);
      }
      //db.getMotifListing(dbId);
    }
  }

}
