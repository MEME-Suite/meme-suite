package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;

import javax.servlet.ServletException;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.Part;
import java.io.*;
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

  public ComponentSequences(HTMLTemplateCache cache, HTMLTemplate info, SequenceDBList db) throws ServletException {
    this.db = db;
    tmplSequences = cache.loadAndCache("/WEB-INF/templates/component_sequences.tmpl");
    prefix = info.containsSubtemplate("prefix") ?
        info.getSubtemplate("prefix").toString() : "sequences";
    description = info.containsSubtemplate("description") ?
        info.getSubtemplate("description").toString() : "sequences";
    title = info.containsSubtemplate("title") ?
        info.getSubtemplate("title") : null;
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

  public void process(FeedbackHandler feedback, HttpServletRequest request,
      FileCoord.Name name, SequenceSpec specification) throws ServletException, IOException {
    Reader reader;
    String source = paramRequire(request, prefix + "_source");
    if (source.equals("text")) {
      String typedSequences = paramRequire(request, prefix + "_text");
      if (typedSequences.length() == 0) {
        if (specification.isRequired()) {
          feedback.whine("No " + description + " provided.");
        }
        return; //TODO return null on failure
      }
      reader = new StringReader(typedSequences);
    } else if (source.equals("file")) {
      // get the reader from the file part and use the file name if possible
      Part filePart = request.getPart(prefix + "_file");
      if (filePart == null || filePart.getSize() == 0) {
        if (specification.isRequired()) {
          feedback.whine("No " + description + " provided.");
        }
        return; //TODO return  null on failure
      }
      name.setOriginalName(getPartFilename(filePart));
      reader = new BufferedReader(new InputStreamReader(filePart.getInputStream(), "UTF-8"));
    } else if (source.equals("embed")) {
      String embededSequences = paramRequire(request, prefix + "_embed");
      if (embededSequences.length() == 0) {
        if (specification.isRequired()) {
          feedback.whine("No " + description + " provided.");
        }
        return; //TODO return null on failure
      }
      reader = new StringReader(embededSequences);
    } else { // database
      Long db_id;
      try {
        db_id = Long.parseLong(paramRequire(request, prefix + "_db"), 10);
      } catch (NumberFormatException e) {
        throw new ServletException("Expected the database ID to be a number", e);
      }

    }
  }
}
