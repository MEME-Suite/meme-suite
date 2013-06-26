package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.*;

import java.io.*;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;


public class Mast extends SubmitJob<Mast.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplFoot;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentMotifs motifs;
  private ComponentSequences sequences;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  
  protected static class Data {
    public String email;

  }

  public Mast() {
    super("MAST");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList db = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/mast.tmpl");
    tmplFoot = cache.loadAndCache("/WEB-INF/templates/footer.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/mast_verify.tmpl");
    header = new ComponentHeader(cache, tmplMain.getSubtemplate("header"), version);
    motifs = new ComponentMotifs(cache, db);
    motifs.enableDBs(false);
    sequences = new ComponentSequences(cache);
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub foot = tmplFoot.toSub();
    foot.set("version", version);
    foot.set("help_email", devContact);
    foot.set("help_email_enc", escapeHTML(devContact));
    HTMLSub main = tmplMain.toSub();
    main.set("header", header.getComponent());
    main.set("footer", foot);
    main.set("motifs", motifs.getComponent("motifs"));
    main.set("sequences", sequences.getComponent("sequences"));
    main.set("job_details", jobDetails.getComponent());
    main.set("adv_btn", advBtn.getComponent());
    main.set("submit_reset", submitReset.getComponent());
    main.set("help", new HTMLSub[]{header.getHelp(), motifs.getHelp(),
        sequences.getHelp(), jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp()});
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
