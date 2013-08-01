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
  private boolean selectFirst;
  private long categoryId;
  private boolean shortOnly;
  private EnumSet<Alphabet> allowedAlphabets;
  boolean selectable;
  boolean identifiable;
  boolean nameable;
  boolean descriable;

  public ListingTemplate(DBList db, HTMLTemplate template, boolean selectFirst,
      long categoryId, boolean shortOnly,
      EnumSet<Alphabet> allowedAlphabets) {
    if (allowedAlphabets == null) {
      throw new NullPointerException("Parameter allowedAlphabets must not be null.");
    }
    if (allowedAlphabets.isEmpty()) {
      throw new IllegalArgumentException(
          "Parameter allowedAlphabets must contain at least one alphabet");
    }
    this.db = db;
    this.template = template;
    this.selectFirst = selectFirst;
    this.categoryId = categoryId;
    this.shortOnly = shortOnly;
    this.allowedAlphabets = allowedAlphabets;
    selectable = template.containsSubtemplate("selected");
    identifiable = template.containsSubtemplate("id");
    nameable = template.containsSubtemplate("name");
    descriable = template.containsSubtemplate("description");
  }

  @Override
  public Iterator<HTMLSub> iterator() {
    return new ListingTemplateIterator();
  }

  private class ListingTemplateIterator implements Iterator<HTMLSub> {
    private DBList.View<Listing> view;
    private boolean first;

    public ListingTemplateIterator() {
      view = db.getListings(categoryId, shortOnly, allowedAlphabets);
      first = true;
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
        if (selectFirst && first && selectable) {
          listing.set("selected", "selected");
        }
        if (identifiable) listing.set("id", data.getID());
        if (nameable) listing.set("name", data.getName());
        if (descriable) listing.set("description", data.getDescription());
      }
      first = false;
      return listing;
    }

    @Override
    public void remove() {
      throw new UnsupportedOperationException("Remove does not make sense here.");
    }
  }
}
