package au.edu.uq.imb.memesuite.servlet.util;


import au.edu.uq.imb.memesuite.data.Alphabet;
import au.edu.uq.imb.memesuite.db.DBList;
import au.edu.uq.imb.memesuite.db.Listing;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;

import java.util.EnumSet;
import java.util.Iterator;

public class ListingTemplate implements Iterable<HTMLSub> {
  private DBList db;
  private HTMLTemplate template;
  private long categoryId;
  private boolean shortOnly;
  private EnumSet<Alphabet> allowedAlphabets;
  boolean setId;
  boolean setName;
  boolean setDesc;

  public ListingTemplate(DBList db, HTMLTemplate template,
      long categoryId, boolean shortOnly, EnumSet<Alphabet> allowedAlphabets) {
    this.db = db;
    this.template = template;
    setId = template.containsSubtemplate("id");
    setName = template.containsSubtemplate("name");
    setDesc = template.containsSubtemplate("description");
  }

  @Override
  public Iterator<HTMLSub> iterator() {
    return new ListingTemplateIterator();
  }

  private class ListingTemplateIterator implements Iterator<HTMLSub> {
    private DBList.ListingView view;

    public ListingTemplateIterator() {
      view = db.getListings(categoryId, shortOnly, allowedAlphabets);
    }

    @Override
    public boolean hasNext() {
      return view.hasNext();
    }

    @Override
    public HTMLSub next() {
      HTMLSub listing = template.toSub();
      Listing data = view.next();
      if (data != null) {
        if (setId) listing.set("id", data.getID());
        if (setName) listing.set("name", data.getName());
        if (setDesc) listing.set("description", data.getDescription());
      }
      return listing;
    }

    @Override
    public void remove() {
      throw new UnsupportedOperationException("Remove does not make sense here.");
    }
  }
}
