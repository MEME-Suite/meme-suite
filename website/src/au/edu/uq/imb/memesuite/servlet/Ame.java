package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.data.MotifDataSource;
import au.edu.uq.imb.memesuite.data.MotifInfo;
import au.edu.uq.imb.memesuite.data.SequenceDataSource;
import au.edu.uq.imb.memesuite.db.MotifDB;
import au.edu.uq.imb.memesuite.db.MotifDBFile;
import au.edu.uq.imb.memesuite.db.MotifDBList;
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


public class Ame extends SubmitJob<Ame.Data> {
  private HTMLTemplate tmplMain;
  private HTMLTemplate tmplVerify;
  private ComponentHeader header;
  private ComponentSequences sequences;
  private ComponentSequences control;
  private ComponentMotifs motifs;
  private ComponentJobDetails jobDetails;
  private ComponentAdvancedOptions advBtn;
  private ComponentSubmitReset submitReset;
  private ComponentFooter footer;

  private static Logger logger = Logger.getLogger("au.edu.uq.imb.memesuite.web.mast");
  
  protected static class Data {
    public String email;
    public String description;
    public SequenceDataSource sequences;
    public SequenceDataSource control;
    public MotifInfo motifs;
  }

  public Ame() {
    super("AME");
  }

  @Override
  public void init() throws ServletException {
    super.init();
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.getAttribute("au.edu.uq.imb.memesuite.cache");
    MotifDBList motifDb = (MotifDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");
    SequenceDBList sequenceDB = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.sequencedb");
    // load the templates
    tmplMain = cache.loadAndCache("/WEB-INF/templates/ame.tmpl");
    tmplVerify = cache.loadAndCache("/WEB-INF/templates/ame_verify.tmpl");
    header = new ComponentHeader(cache, version, tmplMain.getSubtemplate("header"));
    motifs = new ComponentMotifs(cache, tmplMain.getSubtemplate("motifs"), motifDb);
    sequences = new ComponentSequences(cache, tmplMain.getSubtemplate("sequences"), sequenceDB);
    control = new ComponentSequences(cache, tmplMain.getSubtemplate("control"), sequenceDB);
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
    main.set("control", control.getComponent());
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
    FileCoord.Name controlName = namer.createName("control.fa");
    FileCoord.Name motifsName = namer.createName("motifs.meme");
    namer.createName("description");
    namer.createName("address_file");
    SequenceSpec spec = new SequenceSpec(true, false, 1, null, 1, null, null,
        EnumSet.of(Alphabet.DNA, Alphabet.RNA));
    Data data = new Data();
    // get the job details
    data.email = jobDetails.getEmail(request, feedback);
    data.description = jobDetails.getDescription(request);
    // get the sequences
    data.sequences = (SequenceDataSource)sequences.getSequences(spec, sequencesName, request, feedback);
    if (!paramBool(request, "generate")) {
      data.control = (SequenceDataSource)control.getSequences(spec, controlName, request, feedback);
    } else {
      data.control = null;
    }
    data.motifs = motifs.getMotifs(motifsName, request, feedback);
    return data;
  }

  @Override
  protected String getUserEmail(Data data) {
    return data.email;
  }

  @Override
  protected String getUserDescription(Data data) {
    return data.description;
  }

  @Override
  protected HTMLSub generateMessage(Data data) {
    return this.tmplVerify.toSub();
  }

  @Override
  protected String generateCommand(Data data) {
    StringBuilder args = new StringBuilder();
    if (data.control != null) {
      addArgs(args, "-control", data.control.getName());
    }
    addArgs(args, data.sequences.getName());
    if (data.motifs instanceof MotifDataSource) {
      addArgs(args, ((MotifDataSource) data.motifs).getName());
    } else if (data.motifs instanceof MotifDB){
      for (MotifDBFile file : ((MotifDB) data.motifs).getMotifFiles()) {
        addArgs(args, "db/" + file.getFileName());
      }
    }
    return args.toString();
  }

  @Override
  protected List<DataSource> getFileSources(Data data) {
    ArrayList<DataSource> list = new ArrayList<DataSource>();
    list.add(data.sequences);
    if (data.control != null) list.add(data.control);
    if (data.motifs instanceof MotifDataSource) {
      list.add((MotifDataSource) data.motifs);
    }
    return list;
  }

  @Override
  protected void cleanUp(Data data) {
    if (data.sequences != null) {
      if (!data.sequences.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.sequences.getFile());
      }
    }
    if (data.control != null) {
      if (!data.control.getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            data.control.getFile());
      }
    }
    if (data.motifs != null && data.motifs instanceof MotifDataSource) {
      if (!((MotifDataSource) data.motifs).getFile().delete()) {
        logger.log(Level.WARNING, "Unable to delete temporary file " +
            ((MotifDataSource) data.motifs).getFile());
      }
    }
  }
}

