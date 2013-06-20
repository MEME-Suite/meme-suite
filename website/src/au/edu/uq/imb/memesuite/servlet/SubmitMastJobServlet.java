package au.edu.uq.imb.memesuite.servlet;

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


public class SubmitMastJobServlet extends SubmitJobServlet<SubmitMastJobServlet.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplFoot;
  private HTMLTemplate tmplVerify;
  private HTMLTemplate tmplInputMotifs;
  
  protected static class Data {
    public String email;

  }

  public SubmitMastJobServlet() {
    super("MAST");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    HTMLTemplateCache cache = (HTMLTemplateCache)this.getServletContext().getAttribute("au.edu.uq.imb.memesuite.cache");
    this.tmplMain = cache.loadAndCache("/WEB-INF/templates/mast.tmpl");
    this.tmplFoot = cache.loadAndCache("/WEB-INF/templates/footer.tmpl");
    this.tmplVerify = cache.loadAndCache("/WEB-INF/templates/mast_verify.tmpl");
    this.tmplInputMotifs = cache.loadAndCache("/WEB-INF/templates/input_motifs.tmpl");
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub motifs = this.tmplInputMotifs.getSubtemplate("input").toSub();
    motifs.set("prefix", "motifs");
    motifs.empty("text_option_selected");
    motifs.set("file_option_selected", "selected");
    motifs.empty("db_options"); // don't show databases
    motifs.empty("embed_option");// for now hide embed option
    motifs.empty("embed_section");
    HTMLSub foot = this.tmplFoot.toSub();
    foot.set("version", this.version);
    foot.set("help_email", this.devContact);
    foot.set("help_email_enc", escapeHTML(this.devContact));
    HTMLSub main = this.tmplMain.toSub();
    main.set("version", this.version);
    main.set("footer", foot);
    main.set("motifs", motifs);
    main.set("motif_help", this.tmplInputMotifs.getSubtemplate("help"));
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
