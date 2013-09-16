package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.servlet.util.ComponentFooter;
import au.edu.uq.imb.memesuite.servlet.util.FeedbackHandler;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import java.io.*;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;


public class Gomo extends SubmitJob<Gomo.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentFooter footer;
  
  protected static class Data {
    public String email;
    public String description;

  }

  public Gomo() {
    super("GOMO");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    HTMLTemplateCache cache = (HTMLTemplateCache)this.getServletContext().getAttribute("au.edu.uq.imb.memesuite.cache");
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/gomo.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/gomo_verify.tmpl");
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = this.tmplMain.toSub();
    main.set("version", this.version);
    main.set("footer", footer.getComponent());
    response.setContentType("text/html");
    main.output(response.getWriter());
  }

  @Override
  protected Data checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws IOException, ServletException {
    return new Data(); //TODO stub
  }

  @Override
  protected String getUserEmail(Data data) {
    return data.email;
  }

  @Override
  protected String getUserDescription(Data data) {
    return null;  // generated code
  }

  @Override
  protected HTMLSub generateMessage(Data data) {
    return this.tmplVerify.toSub(); //TODO stub
  }

  @Override
  protected String generateCommand(Data data) {
    return ""; //TODO stub
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    return new ArrayList<DataSource>(); //TODO stub
  }

  @Override
  protected void cleanUp(Data data) {

  }
}

