package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.MotifDataSource;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.data.SequenceInfo;
import au.edu.uq.imb.memesuite.db.MotifDBList;
import au.edu.uq.imb.memesuite.db.SequenceDB;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
import au.edu.uq.imb.memesuite.servlet.util.*;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;
import au.edu.uq.imb.memesuite.util.FileCoord;

import java.io.*;
import java.util.*;
import java.util.logging.Level;
import java.util.logging.Logger;

import javax.activation.DataSource;
import javax.servlet.*;
import javax.servlet.http.*;

import static au.edu.uq.imb.memesuite.servlet.util.WebUtils.*;


public class Mcast extends SubmitJob<Mcast.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentMotifs motifs;
  private ComponentSequences sequences;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.mcast");
  
  protected static class Data {
    public String email;
    public String description;
    public MotifDataSource motifs;
    public SequenceInfo sequences;
    public double motifPvThresh;
    public int maxGap;
    public double outputEvThresh;
    public double pseudocountWeight;
  }

  public Mcast() {
    super("MCAST");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList motifDb = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    SequenceDBList sequenceDB = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.sequencedb");
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/mcast.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/mcast_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    motifs = new ComponentMotifs(cache, tmplMain.getSubtemplate("motifs"), motifDb);
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), sequenceDB);
    jobDetails = new ComponentJobDetails(cache);
    advBtn = new ComponentAdvancedOptions(cache);
    submitReset = new ComponentSubmitReset(cache);
    footer = new ComponentFooter(cache, version, contact, devContact);
  }

  @Override
  protected void displayForm(HttpServletRequest request, HttpServletResponse response) throws IOException {
    HTMLSub main = tmplMain.toSub();
    main.set("help", new HTMLSub[]{header.getHelp(), motifs.getHelp(),
        sequences.getHelp(), jobDetails.getHelp(), advBtn.getHelp(),
        submitReset.getHelp(), footer.getHelp()});
    main.set("header", header.getComponent());
    main.set("motifs", motifs.getComponent());
    main.set("sequences", sequences.getComponent());
    main.set("job_details", jobDetails.getComponent());
    main.set("advanced_options", advBtn.getComponent());
    main.set("submit_reset", submitReset.getComponent());
    main.set("footer", footer.getComponent());
    response.setContentType("text/html");
    main.output(response.getWriter());
  }

  @Override
  protected Data checkParameters(FeedbackHandler feedback,
      HttpServletRequest request) throws IOException, ServletException {
    // setup default file names
    FileCoord namer = new FileCoord();
    FileCoord.Name sequencesName = namer.createName("sequences.fa");
    FileCoord.Name motifsName = namer.createName("motifs.txt");
    namer.createName("description");
    namer.createName("address_file");
    SequenceSpec spec = new SequenceSpec(true, false, 1, null, 1, null, null,
        EnumSet.allOf(Alphabet.class));
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the motifs
    data.motifs =  (MotifDataSource)motifs.getMotifs(motifsName, request, feedback);
    if (data.motifs != null) {
      spec.setAllowedAlphabets(EnumSet.of(data.motifs.getAlphabet()));
    }
    // get the sequences
    data.sequences = sequences.getSequences(spec, sequencesName, request, feedback);
    data.motifPvThresh = 0.0005;
    data.maxGap = 50;
    data.outputEvThresh = 10;
    data.pseudocountWeight = 4;
    return data;
  }

  @Override
  protected String getUserEmail(Data data) {
    return data.email;
  }

  @Override
  protected String getUserDescription(Data data) {
    return data.description;  // generated code
  }

  @Override
  protected HTMLSub generateMessage(Data data) {
    return this.tmplVerify.toSub(); //TODO stub
  }

  @Override
  protected String generateCommand(Data data) {
    assert(data.sequences != null);
    assert(data.motifs != null);
//    mcast_webservice [options] <motifs> <sequence db>
//
//          Options:
//            -upseqs <file>        Uploaded sequences
//            -bgweight <b>         Add b * background frequency to each count in query
//            -motif_pvthresh <pv>  p-value threshold for motif hits
//            -max_gap  <gap>       Maximum allowed distance between adjacent hits
//            -output_evthresh <ev> Print matches with E-values less than E
//            -help                 brief help message
    StringBuilder args = new StringBuilder();
    if (data.sequences instanceof SequenceDataSource) {
      addArgs(args, "-upseqs", ((SequenceDataSource) data.sequences).getName());
    }
    addArgs(args, "-bgweight", data.pseudocountWeight);
    addArgs(args, "-motif_pvthresh", data.motifPvThresh);
    addArgs(args, "-max_gap", data.maxGap);
    addArgs(args, "-output_evthresh", data.outputEvThresh);
    addArgs(args, data.motifs.getName());
    if (data.sequences instanceof SequenceDB) {
      addArgs(args, ((SequenceDB) data.sequences).getSequenceName());
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    ArrayList<DataSource> list = new ArrayList<DataSource>();
    if (data.motifs != null) list.add(data.motifs);
    if (data.sequences != null && data.sequences instanceof SequenceDataSource) {
      list.add((SequenceDataSource) data.sequences);
    }
    return list;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.sequences != null && data.sequences instanceof SequenceDataSource) {
      if (!((SequenceDataSource) data.sequences).getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            ((SequenceDataSource) data.sequences).getFile());
      }
    }
    if (data.motifs != null) {
      if (!data.motifs.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.motifs.getFile());
      }
    }
  }
}

