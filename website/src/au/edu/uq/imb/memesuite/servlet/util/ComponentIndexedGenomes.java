package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.data.AlphStd;
import au.edu.uq.imb.memesuite.db.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLSubGenerator;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import javax.servlet.http.HttpServletRequest;
import java.sql.SQLException;
import java.util.EnumSet;
import java.util.logging.Level;
import java.util.logging.Logger;
import java.util.regex.Matcher;
import java.util.regex.Pattern;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.paramRequire;
import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CACHE_KEY;
import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.BED_DB_KEY;

/**
 * Data entry component for BED to FASTA conversions
 */
public class ComponentIndexedGenomes extends PageComponent {
  private ServletContext context;
  private HTMLTemplate tmplGenomes;
  private String prefix;
  private HTMLTemplate title;
  private HTMLTemplate subtitle;


  private static final Pattern DB_ID_PATTERN = Pattern.compile("^\\d+$");
  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.component.indexedgenomes");

  public ComponentIndexedGenomes(ServletContext context, HTMLTemplate info) throws ServletException {
    this.context = context;
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute(CACHE_KEY);
    tmplGenomes = cache.loadAndCache("/WEB-INF/templates/component_indexed_genomes.tmpl");
    prefix = getText(info, "prefix", "indexed_genomes");
    title = getTemplate(info, "title", null);
    subtitle = getTemplate(info, "subtitle", null);
  }

  @Override
  public HTMLSub getComponent() {
    HTMLSub indexedGenomes = tmplGenomes.getSubtemplate("component").toSub();
    indexedGenomes.set("prefix", prefix);
    if (title != null) indexedGenomes.set("title", title);
    if (subtitle != null) indexedGenomes.set("subtitle", subtitle);
    IndexedGenomeDBList db = (IndexedGenomeDBList)context.getAttribute(BED_DB_KEY);
    if (db == null) {
      logger.log(Level.SEVERE, "No genome databases are intalled");
      indexedGenomes.empty("category");
      return indexedGenomes;
    }
    return indexedGenomes;
  }

  @Override
  public HTMLSub getHelp() {
    return this.tmplGenomes.getSubtemplate("help").toSub();
  }

  public IndexedGenomeDB getBedDatabases(HttpServletRequest request) throws ServletException {
    // determine the source
    String source = paramRequire(request, prefix + "_source");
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
    IndexedGenomeDBList db = (IndexedGenomeDBList)context.getAttribute(BED_DB_KEY);
    if (db == null) {
      throw new ServletException("Unable to access the indexed genomes.");
    }
    try {
      return db.getIndexedGenomeListing(dbId);
    } catch (SQLException e) {
      throw new ServletException(e);
    }
  } // getBedDataBases

} //class ComponentBed
