package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletException;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.escapeHTML;

/**
 * TODO input description
 */
public class ComponentFooter extends PageComponent {
  private HTMLTemplate tmplFooter;
  private String version;
  private String contact;
  private String devContact;

  public ComponentFooter(HTMLTemplateCache cache, String version,
      String contact, String devContact) throws ServletException {
    tmplFooter = cache.loadAndCache("/WEB-INF/templates/component_footer.tmpl");
    this.version = version;
    this.contact = contact;
    this.devContact = devContact;
  }

  public HTMLSub getComponent() {
    HTMLSub sub = tmplFooter.getSubtemplate("component").toSub();
    sub.set("version", version);
    sub.set("help_email", devContact);
    sub.set("help_email_enc", escapeHTML(devContact));
    return sub;
  }

  public HTMLSub getHelp() {
    return tmplFooter.getSubtemplate("help").toSub();
  }
}
