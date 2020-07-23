package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.LociDataSource;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import au.edu.uq.imb.memesuite.db.*;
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


public class BedToFasta extends SubmitJob<BedToFasta.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentLoci loci;
  private ComponentIndexedGenomes genomesPanel;
  private ComponentJobDetails jobDetails;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.bedtofasta");
  
  protected class Data extends SubmitJob.JobData {
    public String email;
    public String description;
    public LociDataSource loci;
    public IndexedGenomeDB genome;

    @Override
    public void outputJson(JsonWr out) throws IOException {
      out.startObject();
      out.property("loci", loci);
      out.property("genome_name", genome.getName());
      out.property("genome_description", genome.getDescription());
      out.property("genome_release", genome.getGenomeRelease());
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

  public BedToFasta() {
    super("BEDTOFASTA", "BEDToFasta");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the templates
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute(CACHE_KEY);
    tmplMain = cache.loadAndCache("/WEB-INF/templates/bed_to_fasta.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/bed_to_fasta.tmpl");
    header = new ComponentHeader(cache, msp.getVersion(), tmplMain.getSubtemplate("header"));
    loci = new ComponentLoci(context, tmplMain.getSubtemplate("loci"));
    //genomesPanel = new ComponentIndexedGenomes(context, tmplMain.getSubtemplate("Genomes"));
    jobDetails = new ComponentJobDetails(cache);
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
        /*genomesPanel.getHelp(),*/ jobDetails.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("loci", loci.getComponent());
    //main.set("genomes", genomesPanel.getComponent());
    main.set("job_details", jobDetails.getComponent());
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
    // data.genome = genomePanel.getGenome(request);

    return data;
  } // checkParameters
}
