package au.edu.uq.imb.memesuite.servlet.util;

import au.edu.uq.imb.memesuite.db.Category;
import au.edu.uq.imb.memesuite.db.DBList;
import au.edu.uq.imb.memesuite.template.HTMLSub;
import au.edu.uq.imb.memesuite.template.HTMLTemplate;

import java.util.Iterator;

/**
 * TODO input description
 */
public class CategoryTemplate implements Iterable<HTMLSub> {
  private DBList db;
  private HTMLTemplate template;
  private boolean selectFirst;
  boolean selectable;
  boolean identifiable;
  boolean nameable;

  public CategoryTemplate(DBList db, HTMLTemplate template, boolean selectFirst) {
    this.db = db;
    this.template = template;
    this.selectFirst = selectFirst;
    selectable = template.containsSubtemplate("selected");
    identifiable = template.containsSubtemplate("id");
    nameable = template.containsSubtemplate("name");
  }
  
  @Override
  public Iterator<HTMLSub> iterator() {
    return new CategoryTemplateIterator();
  }

  private class CategoryTemplateIterator implements Iterator<HTMLSub> {
    private DBList.View<Category> view;
    private boolean first;

    public CategoryTemplateIterator() {
      view = db.getCategories();
      first = true;
    }

    @Override
    public boolean hasNext() {
      return view.hasNext();
    }

    @Override
    public HTMLSub next() {
      HTMLSub category = template.toSub();
      Category data = view.next();
      if (data != null) {
        if (selectFirst && first && selectable) {
          category.set("selected", "selected");
        }
        if (identifiable) category.set("id", data.getID());
        if (nameable) category.set("name", data.getName());
      }
      first = false;
      return category;
    }

    @Override
    public void remove() {
      throw new UnsupportedOperationException("Remove does not make sense here.");
    }
  }
}
