package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletException;

/**
 * TODO input description
 */
public class ComponentAdvancedOptions extends PageComponent {
  private HTMLTemplate tmplAdvBtn;
  private String id;
  private String title;
  private String change_fn;
  private String reset_fn;

  public ComponentAdvancedOptions(HTMLTemplateCache cache) throws ServletException {
    tmplAdvBtn = cache.loadAndCache("/WEB-INF/templates/component_adv_btn.tmpl");
    id = "options_btn";
    title = null;
    change_fn = "options_changed";
    reset_fn = "options_reset";
  }

  public HTMLSub getComponent() {
    HTMLSub sub = tmplAdvBtn.getSubtemplate("component").toSub();
    sub.set("id", id);
    sub.set("title", title);
    sub.set("change_fn", change_fn);
    sub.set("reset_fn", reset_fn);
    return sub;
  }

  public HTMLSub getHelp() {
    return tmplAdvBtn.getSubtemplate("help").toSub();
  }
}
