package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.db.CismapperDB;
import au.edu.uq.imb.memesuite.db.CismapperDBSecondary;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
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


public class Cismapper extends SubmitJob<Cismapper.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentCismapper cismapperSequences;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.cismapper");
  
  protected class Data extends SubmitJob.JobData {
    public String email;
    public String description;
    public CismapperDB cismapperSequences;
    public Double threshold;
    public Integer shuffleRounds;
    public boolean multiGenome;

    @Override
    public void outputJson(JsonWr out) throws IOException {
      out.startObject();
      out.property("cismapperSequences", cismapperSequences);
      if (threshold != null) out.property("threshold", threshold);
      if (shuffleRounds != null) out.property("shuffleRounds", shuffleRounds);
      out.property("multiGenome", multiGenome);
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
  //    cismapper_webservice [options] <locus_file> <rna_source> 
  //
  //      Options:
  //
  //	-tissues <tissues>		comma-separated list (no spaces) of tissue names 
  //	-histone-root <hrd>		histone root directory 
  //	-histone-names <hnames>		comma-separated list (no spaces) of histone names
  //	-max-link-distances <mlds>	comma-separated list of maximum distances between an RE and its target
  //	-expression-root <erd>		expression root directory
  //	-expression-file-type <eft>	file type of expression files
  //	-annotation-file-name <afile>	annotation file name
  //	-annotation-type <atype>	type of annotation [Gencode|RefSeq]
  //	-transcript-types <ttypes>	types of transcript to use from annotation file
  //	-min-feature-count <mfc>	only consider links where there is both histone and
  //					expression data for at least this many tissues: default: 7
  //	-min-max-expression <mme>	maximum expression of a target must be at least <mme> for
  //					the target to be included in the map; default: 2
  //	-max-html-score <mhs>		only include links with this score or better in the HTML
  //
  //      Files present in the server cismapper databases can be specified by appending 'db/'
  //      to the file name.
      StringBuilder args = new StringBuilder();
      if (shuffleRounds != null) addArgs(args, "-shuffle_scores", shuffleRounds);
      if (threshold != null) addArgs(args, "-t", threshold);
      addArgs(args, motifs.getName());
      addArgs(args, "db/" + cismapperSequences.getGoMapFileName());
      addArgs(args, "db/" + cismapperSequences.getSequenceFileName());
      addArgs(args, "db/" + cismapperSequences.getBackgroundFileName());
      if (multiGenome) {
        for (CismapperDBSecondary secondary : cismapperSequences.getSecondaries()) {
          addArgs(args, "db/" + secondary.getSequenceFileName());
          addArgs(args, "db/" + secondary.getBackgroundFileName());
        }
      }
      return args.toString();
    }
  
    @Override
    public List<DataSource> files() {
      ArrayList<DataSource> list = new ArrayList<DataSource>();
      if (motifs != null) list.add(motifs);
      return list;
    }
  
    @Override
    public void cleanUp() {
      if (motifs != null) {
        if (!motifs.getFile().delete()) {
          logger.log(Level.WARNING, "Unable to delete temporary file " +
              motifs.getFile());
        }
      }
    }
  }

  public Cismapper() {
    super("GOMO", "GOMo");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/cismapper.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/cismapper_verify.tmpl");
    header = new ComponentHeader(cache, msp.getVersion(), tmplMain.getSubtemplate("header"));
    cismapperSequences = new ComponentCismapper(context, tmplMain.getSubtemplate("cismapper_sequences"));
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
    main.set("help", new HTMLSub[]{header.getHelp(), motifs.getHelp(),
        cismapperSequences.getHelp(), jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("motifs", motifs.getComponent(request.getParameter("motifs_embed")));
    main.set("cismapper_sequences", cismapperSequences.getComponent());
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
    FileCoord.Name motifsName = namer.createName("motifs.meme");
    namer.createName("description");
    namer.createName("uuid");
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the sequences
    data.cismapperSequences = cismapperSequences.getCismapperSequences(request);
    data.threshold = paramNumber(feedback, "q-value threshold", request, "threshold", 0.0, 0.5, 0.05);
    data.shuffleRounds = paramInteger(feedback, "shuffle rounds", request, "shuffle_rounds", 1, null, 10);
    data.multiGenome = paramBool(request, "multi_genome");
    return data;
  }
}

