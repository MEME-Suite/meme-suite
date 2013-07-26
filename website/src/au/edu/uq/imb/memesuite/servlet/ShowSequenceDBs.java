package au.edu.uq.imb.memesuite.servlet;

import au.edu.uq.imb.memesuite.db.Category;
import au.edu.uq.imb.memesuite.db.DBList;
import au.edu.uq.imb.memesuite.db.Listing;
import au.edu.uq.imb.memesuite.db.SequenceDBList;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;
import au.edu.uq.imb.memesuite.template.HTMLTemplateCache;

import javax.servlet.ServletContext;
import javax.servlet.ServletException;
import javax.servlet.http.HttpServlet;
import javax.servlet.http.HttpServletRequest;
import javax.servlet.http.HttpServletResponse;
import java.io.IOException;
import java.util.Iterator;

/**
 * TODO input description
 */
public class ShowSequenceDBs extends HttpServlet {
  private HTMLTemplate template;
  private HTMLTemplate categoryTemplate;
  private HTMLTemplate listingTemplate;
  private SequenceDBList sequenceDBList;

  public ShowSequenceDBs() { }

  @Override
  public void init() throws ServletException {
    ServletContext context = this.getServletContext();
    HTMLTemplateCache cache = (HTMLTemplateCache)context.
        getAttribute("au.edu.uq.imb.memesuite.cache");
    template = cache.loadAndCache("/WEB-INF/templates/show_sequence_dbs.tmpl");
    categoryTemplate = template.getSubtemplate("content").getSubtemplate("category");
    listingTemplate = template.getSubtemplate("content").getSubtemplate("listing");
    sequenceDBList = (SequenceDBList)context.getAttribute("au.edu.uq.imb.memesuite.motifdb");

  }

  @Override
  public void doGet(HttpServletRequest request, HttpServletResponse response)
      throws IOException, ServletException {
    display(request, response);
  }

  @Override
  public void doPost(HttpServletRequest request, HttpServletResponse response)
      throws IOException, ServletException {
    display(request, response);
  }

  private void display(HttpServletRequest request, HttpServletResponse response)
      throws IOException, ServletException {
    response.setContentType("text/html");
    template.output(response.getWriter());
  }

  private class AllSequenceDbs implements Iterable<HTMLSub> {
    @Override
    public java.util.Iterator<HTMLSub> iterator() {
      return new Iterator();
    }

    private class Iterator implements java.util.Iterator<HTMLSub> {
      private DBList.CategoryView categoryView;
      public Iterator() {
        categoryView = sequenceDBList.getCategories();
      }

      @Override
      public boolean hasNext() {
        return categoryView.hasNext();
      }

      @Override
      public HTMLSub next() {
        Category category = categoryView.next();
        HTMLSub out = categoryTemplate.toSub();
        out.set("id", category.getID());
        out.set("name", category.getName());
        out.set("listing", new AllListingsOfCategory(category.getID()));
        return out;
      }

      @Override
      public void remove() {
        throw new UnsupportedOperationException("Remove is not supported");
      }
    }
  }

  private class AllListingsOfCategory implements Iterable<HTMLSub> {
    private long id;

    public AllListingsOfCategory(long id) {
      this.id = id;
    }

    @Override
    public java.util.Iterator<HTMLSub> iterator() {
      return new Iterator();
    }

    private class Iterator implements java.util.Iterator<HTMLSub> {
      private DBList.ListingView listingView;

      public Iterator() {
        listingView = sequenceDBList.getListings(id);
      }

      @Override
      public boolean hasNext() {
        return listingView.hasNext();
      }

      @Override
      public HTMLSub next() {
        Listing listing = listingView.next();
        HTMLSub out = listingTemplate.toSub();
        out.set("name", listing.getName());
        out.set("description", listing.getDescription());
        return out;
      }

      @Override
      public void remove() {
        throw new UnsupportedOperationException("Remove is not supported");
      }
    }
  }
}
