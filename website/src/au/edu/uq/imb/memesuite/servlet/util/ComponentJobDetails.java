package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletException;

/**
 * TODO input description
 */
public class ComponentJobDetails {
  private HTMLTemplate tmplJobDetails;

  public ComponentJobDetails(HTMLTemplateCache cache) throws ServletException {
    tmplJobDetails = cache.loadAndCache("/WEB-INF/templates/component_job_details.tmpl");
  }

  public HTMLSub getComponent() {
    return tmplJobDetails.getSubtemplate("component").toSub();
  }

  public HTMLSub getHelp() {
    return tmplJobDetails.getSubtemplate("help").toSub();
  }
}
