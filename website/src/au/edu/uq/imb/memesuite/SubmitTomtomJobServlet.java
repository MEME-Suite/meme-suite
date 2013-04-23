package au.edu.uq.imb.memesuite;

import java.io.*;
import java.text.ParseException;
import java.util.*;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.WebUtils.*;


public class SubmitTomtomJobServlet extends SubmitJobServlet<SubmitTomtomJobServlet.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplFoot;
  private HTMLTemplate tmplVerify;
  
  protected static class Data {
    public String email;

  }

  public SubmitTomtomJobServlet() {
    super("TOMTOM");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the template
    try {
      this.tmplMain = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/tomtom.tmpl"));
      this.tmplFoot = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/footer.tmpl"));
      this.tmplVerify = HTMLTemplate.load(this.getServletContext().getResourceAsStream(
            "/WEB-INF/templates/tomtom_verify.tmpl"));
    } catch (IOException e) {
      throw new ServletException("Unable to read template file", e);
    } catch (ParseException e) {
      throw new ServletException("Template file contains errors.", e);
    }
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    //TODO parse inline motifs
    int inlineCount = 0;
    String inlineName = "";
    String inlineMotifs = "";

    HTMLSub foot = this.tmplFoot.toSub();
    foot.set("version", this.version);
    foot.set("help_email", this.devContact);
    foot.set("help_email_enc", escapeHTML(this.devContact));

    HTMLSub main = this.tmplMain.toSub();
    main.set("version", this.version);
    main.set("footer", foot);

    if (inlineCount > 0) {
      main.set("consensus_div_display", "none");
      HTMLSub inline = main.getSub("inline_motifs_section");
      inline.set("count", inlineCount);
      inline.set("name", inlineName);
      inline.set("motifs", inlineMotifs);
    } else {
      main.empty("choose_inline_section", "inline_motifs_section");
      main.set("consensus_radio_tag", "checked");
      main.set("consensus_div_display", "block");
    }

    //TODO load/set motif dbs
    main.set("dbs", "");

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

