package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.LociDataSource;
import au.edu.uq.imb.memesuite.db.TgeneDB;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;
import au.edu.uq.imb.memesuite.util.JsonWr;

import java.io.*;
import java.util.*;
import java.util.logging.Level;
import java.util.logging.Logger;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;
import static au.edu.uq.imb.memesuite.servlet.ConfigurationLoader.CACHE_KEY;


public class Tgene extends SubmitJob<Tgene.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentLoci loci;
  private ComponentTgene tgenePanel;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.tgene");
  
  protected class Data extends SubmitJob.JobData {
    public String email;
    public String description;
    public LociDataSource loci;
    public TgeneDB tgenePanel;
    String tissues;
    String histone_root;
    String histone_names;
    String max_link_distances;
    String rna_source;
    String expression_root;
    String annotation_file_name ;
    String transcript_types;
    boolean use_gene_ids;
    double lecat;
    public double max_html_pvalue;
    public boolean no_closest_locus;
    public boolean no_closest_tss;

    @Override
    public void outputJson(JsonWr out) throws IOException {
      out.startObject();
      out.property("loci", loci);
      out.property("tgenePanel", tgenePanel);
      out.property("tissues", tissues);
      out.property("histone_root", histone_root);
      out.property("histone_names", histone_names);
      out.property("max_link_distances", max_link_distances);
      out.property("rna_source", rna_source);
      out.property("expression_root", expression_root);
      out.property("annotation_file_name", annotation_file_name);
      out.property("transcript_types", transcript_types);
      out.property("use_gene_ids", use_gene_ids);
      out.property("lecat", lecat);
      out.property("max_html_pvalue", max_html_pvalue);
      out.property("no_closest_locus", no_closest_locus);
      out.property("no_closest_tss", no_closest_tss);
      out.endObject();
    }

    @Override
    public String email() {
      return email;
    }
  
    @Override
    public String description() {
      return description;
    }

    @Override
    public String emailTemplate() {
      return tmplVerify.getSubtemplate("message").toString();
    }

    @Override
    public String cmd() {
    // Refer to scripts/tgene_webservice.pl.in
      StringBuilder args = new StringBuilder();
      addArgs(args, loci.getName());
      addArgs(args, "-tissues", tgenePanel.getTissues());
      addArgs(args, "-histone-root", "db/"+tgenePanel.getHistoneRoot());
      addArgs(args, "-histone-names", tgenePanel.getHistoneNames());
      addArgs(args, "-max-link-distances", tgenePanel.getMaxLinkDistances());
      addArgs(args, "-rna-source", tgenePanel.getRnaSource());
      addArgs(args, "-expression-root", "db/"+tgenePanel.getExpressionRoot());
      addArgs(args, "-annotation-file-name", "db/"+tgenePanel.getAnnotationFileName());
      addArgs(args, "-transcript-types", tgenePanel.getTranscriptTypes());
      if (tgenePanel.getUseGeneIds().equals("true")) { 
        addArgs(args, "-use-gene-ids");
      };
      addArgs(args, "-lecat", tgenePanel.getLecat());
      addArgs(args, "-min-feature-count", "3");
      addArgs(args, "-max-html-pvalue", max_html_pvalue);
      if (no_closest_locus) addArgs(args, "-no-closest-locus");
      if (no_closest_tss) addArgs(args, "-no-closest-tss");
      return args.toString();
    }
  
    @Override
    public List<DataSource> files() {
      ArrayList<DataSource> list = new ArrayList<DataSource>();
      if (loci != null) list.add(loci);
      return list;
    }
  
    @Override
    public void cleanUp() {
      if (loci != null) {
        if (!loci.getFile().delete()) {
          logger.log(Level.WARNING, "Unable to delete temporary file " +
              loci.getFile());
        }
      }
    }
  }

  public Tgene() {
    super("TGENE", "T-Gene");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the templates
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute(CACHE_KEY);
    tmplMain = cache.loadAndCache("/WEB-INF/templates/tgene.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/tgene_verify.tmpl");
    header = new ComponentHeader(cache, msp.getVersion(), tmplMain.getSubtemplate("header"));
    loci = new ComponentLoci(context, tmplMain.getSubtemplate("loci"));
    tgenePanel = new ComponentTgene(context, tmplMain.getSubtemplate("tgene_panel"));
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache, jobTable.getCount(), jobTable.getDuration());
    footer = new ComponentFooter(cache, msp);
  }

  @Override
  public String title() {
    return tmplVerify.getSubtemplate("title").toString();
  }

  @Override
  public String subtitle() {
    return tmplVerify.getSubtemplate("subtitle").toString();
  }

  @Override
  public String logoPath() {
    return tmplVerify.getSubtemplate("logo").toString();
  }

  @Override
  public String logoAltText() {
    return tmplVerify.getSubtemplate("alt").toString();
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response, long quotaMinWait) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), loci.getHelp(),
        tgenePanel.getHelp(), jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("loci", loci.getComponent());
    main.set("tgene_panel", tgenePanel.getComponent());
    main.set("job_details", jobDetails.getComponent());
    main.set("advanced_options", advBtn.getComponent());
    main.set("submit_reset", submitReset.getComponent(quotaMinWait));
    main.set("footer", footer.getComponent());
    response.setContentType("text/html; charset=UTF-8");
    main.output(response.getWriter());
  }

  @Override
  protected Data checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws IOException, ServletException {
    // setup default file names
    FileCoord namer = new FileCoord();
    FileCoord.Name lociName = namer.createName("loci.bed");
    namer.createName("description");
    namer.createName("uuid");
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the loci
    data.loci = (LociDataSource)loci.getLoci(lociName, request, feedback);
    // get the panel 
    data.tgenePanel = tgenePanel.getTgenePanel(request);
    // get advanced options
    data.max_html_pvalue = paramNumber(feedback, "maximum HTML p-value", request, "max_html_pvalue", 0.0, 1.0, 0.05);
    data.no_closest_locus = paramBool(request, "no_closest_locus");
    data.no_closest_tss = paramBool(request, "no_closest_tss");

    return data;
  } // checkParameters
}
