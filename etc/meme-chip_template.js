pre_load_setup();


/*
 * name_from_source
 *
 * Makes a file name more human friendly to read.
 */
function name_from_source(source) {
  if (source == "-") {
    return "-"
  }
  //assume source is a file name
  var file = source.replace(/^.*\/([^\/]+)$/,"$1");
  var noext = file.replace(/\.[^\.]+$/, "");
  return noext.replace(/_/g, " ");
}

/*
 * pre_load_setup
 *
 *  Sets up initial variables which may be
 *  required for the HTML document creation.
 */
function pre_load_setup() {
  var seq_db = data['sequence_db'];
  if (!seq_db['name']) seq_db['name'] = name_from_source(seq_db['source']);
  // get the names of the motif databases
  var dbs = data['motif_dbs'];
  for (var i = 0; i < dbs.length; i++) {
    var db = dbs[i];
    if (!db['name']) db['name'] = name_from_source(db['source']);
  }
}

/*
 * $
 *
 * Shorthand function for getElementById
 */
function $(el) {
  return document.getElementById(el);
}

/*
 * coords
 *
 * Calculates the x and y offset of an element.
 * From http://www.quirksmode.org/js/findpos.html
 */
function coords(elem) {
  var myX = myY = 0;
  if (elem.offsetParent) {
    do {
      myX += elem.offsetLeft;
      myY += elem.offsetTop;
    } while (elem = elem.offsetParent);
  }
  return [myX, myY];
}

/*
 * help_popup
 *
 * Moves around help pop-ups so they appear
 * below an activator.
 */
function help_popup(activator, popup_id) {
  if (help_popup.popup === undefined) {
    help_popup.popup = null;
  }
  if (help_popup.activator === undefined) {
    help_popup.activator = null;
  }

  if (typeof(activator) == 'undefined') { // no activator so hide
    help_popup.popup.style.display = 'none';
    help_popup.popup = null;
    return;
  }
  var pop = $(popup_id);
  if (pop == help_popup.popup) {
    if (activator == help_popup.activator) {
      //hide popup (as we've already shown it for the current help button)
      help_popup.popup.style.display = 'none';
      help_popup.popup = null;
      return; // toggling complete!
    }
  } else if (help_popup.popup != null) {
    //activating different popup so hide current one
    help_popup.popup.style.display = 'none';
  }
  help_popup.popup = pop;
  help_popup.activator = activator;

  //must make the popup visible to measure it or it has zero width
  pop.style.display = 'block';
  var xy = coords(activator);
  var padding = 10;
  var edge_padding = 15;
  var scroll_padding = 15;

  var pop_left = (xy[0] + (activator.offsetWidth / 2)  - (pop.offsetWidth / 2));
  var pop_top = (xy[1] + activator.offsetHeight + padding);

  // ensure the box is not past the top or left of the page
  if (pop_left < 0) pop_left = edge_padding;
  if (pop_top < 0) pop_top = edge_padding;
  // ensure the box does not cause horizontal scroll bars
  var page_width = null;
  if (window.innerWidth) {
    page_width = window.innerWidth;
  } else if (document.body) {
    page_width = document.body.clientWidth;
  }
  if (page_width) {
    if (pop_left + pop.offsetWidth > page_width) {
      pop_left = page_width - pop.offsetWidth - edge_padding - scroll_padding; //account for scrollbars
    }
  }

  pop.style.left = pop_left + "px";
  pop.style.top = pop_top + "px";
}

function make_tiled_logos() {
  var dna_alphabet = new Alphabet("ACGT", "A 0.25 C 0.25 G 0.25 T 0.25");
  var groups = data['groups'];
  var motifs = data['motifs'];
  var seq_len = data["sequence_db"]["centrimo_seqlen"];
  var logos = $('logos');
  var sync_tables = [];
  toggle_class(logos, "more_logos", 1);

  for (var i = 0; i < groups.length; i++) {
    var alignment = groups[i];
    // calculate the alignment length
    var align_len = 0;
    for (var j = 0; j < alignment.length; j++) {
      var align = alignment[j];
      var len = align['offset'] + motifs[align["motif"]]["len"];
      if (align_len < len) align_len = len;
    }
    // create the box to hold group
    var motifbox = document.createElement('div');
    motifbox.className = "motifbox";
    // create a table to display this cluster of motifs
    var tbl = document.createElement('table');
    tbl.className = "motifs";
    sync_tables.push(tbl);
    // create the table header
    var thead = document.createElement('thead');
    tbl.appendChild(thead);
    var rhead = thead.insertRow(thead.rows.length);
    add_text_header_cell(rhead, "Motif Logos");
    add_text_header_cell(rhead, "Source");
    add_text_header_cell(rhead, "E-value");
    add_text_header_cell(rhead, "Similar Known Motifs");
    add_text_header_cell(rhead, "Distribution");

    // insert motifs in the table
    var tbody = document.createElement('tbody');
    tbl.appendChild(tbody);
    for (var j = 0; j < alignment.length; j++) {
      make_alignment_row(dna_alphabet, seq_len, motifs, tbody, align_len, alignment[j], j != 0);
    }
    motifbox.appendChild(tbl);
    motifbox.appendChild(make_flip(motifbox));
    if (alignment.length > 1) 
      motifbox.appendChild(make_expand(motifbox, alignment.length));
    logos.appendChild(motifbox);
  }
  sync_table_columns(sync_tables);
  toggle_class(logos, "more_logos", 0);
}

function make_alignment_row(alphabet, seq_len, motifs, tbody, align_len, align, more) {
  // create the row
  var row = tbody.insertRow(tbody.rows.length);
  if (more) row.className = "more_logo";
  // get the motif information
  var motif = motifs[align["motif"]];
  var pspm = new Pspm(motif["pwm"], motif["id"], 0, 0, 
      motif["motif_nsites"], motif["motif_evalue"]);
  // add the aligned logos
  var cell = document.createElement("td");
  cell.appendChild(make_logo(alphabet, pspm, align["rc"], 
        align["offset"], "normal_logo"));
  cell.appendChild(make_logo(alphabet, pspm, !align["rc"], 
      align_len - (align["offset"] + motif["len"]), "flipped_logo"));
  row.appendChild(cell);
  // add the motif source
  if (motif["prog"] == "meme") {
    var link = document.createElement("a");
    link.appendChild(document.createTextNode("MEME"));
    link.href = "meme_out/meme.html#motif_" + motif["id"];
    add_cell(row, link);
  } else if (motif["prog"] == "dreme") {
    var link = document.createElement("a");
    link.appendChild(document.createTextNode("DREME"));
    link.href = "dreme_out/dreme.html?more=" + motif["id"];
    add_cell(row, link);
  } else { // AME
    cell = document.createElement("td");
    var ame_link = document.createElement("a");
    var name = (motif["alt"]? motif["alt"] + " (" + motif["id"] + ")" : motif["id"]);
    ame_link.appendChild(document.createTextNode("AME"));
    ame_link.appendChild(document.createElement("br"));
    ame_link.appendChild(document.createTextNode(name));
    ame_link.href = "ame_out/ame.html#db_" + motif["db"] + "_motif_" + encodeURIComponent(motif["id"]);
    cell.appendChild(ame_link);
    row.appendChild(cell);
  }
  add_text_cell(row, toExp(motif["sig"], 2));
  cell = document.createElement("td");
  var matches = motif["tomtom_matches"];
  for (var i = 0; i < matches.length && i < 3; i++) {
    var match = matches[i];
    if (i != 0) cell.appendChild(document.createElement("br"));
    var link = document.createElement("a");
    link.href = motif["prog"] + "_tomtom_out/tomtom.html#match_q_" + 
      motif["id"] + "_t_" + (match["db"] + 1) + "_" + match["id"];
    var name = (match["alt"]? match["alt"] + " (" + match["id"] + ")" : match["id"]);
    link.appendChild(document.createTextNode(name));
    cell.appendChild(link);
  }
  row.appendChild(cell);
  if (motif["centrimo_sites"]) {
    var canvas = document.createElement("canvas");
    canvas.width = 200;
    canvas.height = 90;
    var rset = new CentrimoRSet(seq_len);
    rset.add(motif["len"], motif["centrimo_total_sites"], motif["centrimo_sites"]);
    var graph = new CentrimoGraph(rset, triangular_weights(20));
    graph.draw_lines(canvas.getContext("2d"), canvas.width, canvas.height);
    var link = document.createElement("a");
    link.appendChild(canvas);
    var db = motif["db"];
    if (db == -1) {
      db = 0;
    } else if (db == -2) {
      if (data["programs"]["meme"]["count"] > 0) {
        db = 1;
      } else {
        db = 0;
      }
    } else {
      if (data["programs"]["meme"]["count"] > 0) db++;
      if (data["programs"]["dreme"]["count"] > 0) db++;
    }
    link.href = "centrimo_out/centrimo.html?show=db" + db + "+" + encodeURIComponent(motif["id"]);
    add_cell(row, link);
  } else {
    add_text_cell(row, "Not Centrally Enriched");
  }
}

function make_logo(alphabet, pspm, rc, offset, className) {
  if (rc) pspm = pspm.copy().reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, offset);
  var canvas = document.createElement('canvas');
  canvas.height = 90;
  canvas.width = 0;
  canvas.className = className;
  draw_logo_on_canvas(logo, canvas, false);
  return canvas;
}

function make_flip(target) {
  var flip_activator = document.createElement('span');
  flip_activator.className = "action";
  flip_activator.appendChild(document.createTextNode("Reverse Complement \u21C6"));
  flip_activator.flip_target = target;
  flip_activator.onclick = flip_logos;
  return flip_activator;
}

function flip_logos() {
  toggle_class(this.flip_target, "flipped_logos");
}

function make_expand(target, nmotifs) {
  var control = document.createElement('span');
  var activator = document.createElement('span');
  activator.appendChild(document.createTextNode("Show " + (nmotifs - 1) + 
        " More \u21A7"));
  activator.className = "action more_action";
  activator.expand_target = target;
  activator.onclick = more_logos;
  control.appendChild(activator);
  var deactivator = document.createElement('span');
  deactivator.appendChild(document.createTextNode("Show  Less \u21A5"));
  deactivator.className = "action less_action";
  deactivator.expand_target = target;
  deactivator.onclick = less_logos;
  control.appendChild(deactivator);
  return control;
}

function more_logos() {
  toggle_class(this.expand_target, "more_logos", 1);
}

function less_logos() {
  toggle_class(this.expand_target, "more_logos", 0);
}

/*
 * add_cell
 *
 * Add a cell to the table row.
 */
function add_cell(row, node, cls) {
  var cell = row.insertCell(row.cells.length);
  if (node) cell.appendChild(node);
  if (cls) cell.className = cls;
}

/*
 * add_cell
 *
 * Add a header cell to the table row.
 */
function add_header_cell(row, node, cls) {
  var th = document.createElement("th");
  row.appendChild(th);
  if (node) th.appendChild(node);
  if (cls) th.className = cls;
}

/*
 * add_text_cell
 *
 * Add a text cell to the table row.
 */
function add_text_cell(row, text, cls) {
  var node = null;
  if (typeof(text) != 'undefined') node = document.createTextNode(text);
  add_cell(row, node, cls);
}

/*
 * add_text_header_cell
 *
 * Add a text header cell to the table row.
 */
function add_text_header_cell(row, text, cls) {
  var node = null;
  if (typeof(text) != 'undefined') node = document.createTextNode(text);
  add_header_cell(row, node, cls);
}

/*
 * toggle_class
 *
 * Adds or removes a class from the node. If the parameter 'enabled' is not 
 * passed then the existence of the class will be toggled, otherwise it will be
 * included if enabled is true.
 */
function toggle_class(node, cls, enabled) {
  var classes = node.className;
  var list = classes.replace(/^\s+/, '').replace(/\s+$/, '').split(/\s+/);
  var found = false;
  for (var i = 0; i < list.length; i++) {
    if (list[i] == cls) {
      list.splice(i, 1);
      i--;
      found = true;
    }
  }
  if (enabled === undefined) {
    if (!found) list.push(cls);
  } else {
    if (enabled) list.push(cls);
  }
  node.className = list.join(" ");
}

/*
 * sync_table_columns
 *
 * Sets the column widths to be the maximum of the required column widths
 *
 */
function sync_table_columns(tables) {
  var colw = [];
  for (var t = 0; t < tables.length; t++) {
    var table = tables[t];
    for (var r = 0; r < table.rows.length; r++) {
      var row = table.rows[r];
      for (var c = colw.length; c < row.cells.length; c++) {
        colw[c] = 0;
      }
      for (var c = 0; c < row.cells.length; c++) {
        var cell = row.cells[c];
        if (cell.offsetWidth > colw[c]) colw[c] = cell.offsetWidth;
      }
    }
  }
  for (var t = 0; t < tables.length; t++) {
    var table = tables[t];
    for (var r = 0; r < table.rows.length; r++) {
      var row = table.rows[r];
      for (var c = 0; c < row.cells.length; c++) {
        var cell = row.cells[c];
        cell.style.width = colw[c] + "px";
      }
    }
  }
}

function toExp(num, prec) {
  if (typeof(num) === "number") return num.toExponential(prec);
  return "";
}
