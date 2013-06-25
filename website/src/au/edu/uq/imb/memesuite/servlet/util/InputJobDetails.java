package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletException;

/**
 * TODO input description
 */
public class InputJobDetails {
  private HTMLTemplate tmplQueue;

  public InputJobDetails(HTMLTemplateCache cache) throws ServletException {
    tmplQueue = cache.loadAndCache("/WEB-INF/templates/input_queue.tmpl");
  }

  public HTMLSub getInput() {
    return tmplQueue.getSubtemplate("input").toSub();
  }

  public HTMLSub getHelp() {
    return tmplQueue.getSubtemplate("help").toSub();
  }
}
