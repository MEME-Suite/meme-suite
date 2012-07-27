
var DelayLogoTask = function(logo, canvas) {
  this.logo = logo;
  this.canvas = canvas;
};

DelayLogoTask.prototype.run = function () {
  draw_logo_on_canvas(this.logo, this.canvas, false);
};

/*
 * sync_table_header
 *
 * Sets the header widths to be the maximum of the required column widths
 *
 */
function sync_table_header(tbl_head, tbl_body) {
  var t, r, c;
  var table, row, cell;
  var colw;
  colw = [];

  for (r = 0; r < tbl_body.rows.length; r++) {
    row = tbl_body.rows[r];
    for (c = colw.length; c < row.cells.length; c++) {
      colw[c] = 0;
    }
    for (c = 0; c < row.cells.length; c++) {
      cell = row.cells[c];
      if (cell.offsetWidth > colw[c]) colw[c] = cell.offsetWidth;
    }
  }
  for (r = 0; r < tbl_head.rows.length; r++) {
    row = tbl_head.rows[r];
    for (c = 0; c < row.cells.length; c++) {
      cell = row.cells[c];
      cell.style.width = colw[c] + "px";
    }
  }
}

function make_logo(alphabet, pspm, rc, offset, className) {
  if (rc) pspm = pspm.copy().reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, offset);
  var canvas = document.createElement('canvas');
  canvas.height = 50;
  canvas.width = 0;
  canvas.className = className;
  size_logo_on_canvas(logo, canvas, false);
  add_draw_task(canvas, new DelayLogoTask(logo, canvas));
  return canvas;
}

function make_small_logo(alphabet, pspm, rc, offset, className) {
  if (rc) pspm = pspm.copy().reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, offset);
  var canvas = document.createElement('canvas');
  canvas.height = 38;
  canvas.width = 0;
  canvas.className = className;
  size_logo_on_canvas(logo, canvas, false);
  window.setTimeout(draw_logo_on_canvas, 1, logo, canvas, false);
  return canvas;
}

function make_large_logo(alphabet, pspm, rc, offset, className) {
  if (rc) pspm = pspm.copy().reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, offset);
  var canvas = document.createElement('canvas');
  canvas.height = 200;
  canvas.width = 0;
  canvas.className = className;
  size_logo_on_canvas(logo, canvas, false);
  add_draw_task(canvas, new DelayLogoTask(logo, canvas));
  return canvas;
}

function make_sym_btn(symbol, title, action) {
  var box;
  box = document.createElement("div");
  box.className = "sym_btn";
  box.appendChild(document.createTextNode(symbol));
  box.title = title;
  box.onclick = action;
  return box;
}

function make_motif_table_entry(row, alphabet, ordinal, motif, colw) {
  "use strict";
  function ev_sig(evalue_str) {
    "use strict";
    var ev_re, match, sig, exp, num;
    ev_re = /^(.*)e(.*)$/;
    if (match = ev_re.exec(evalue_str)) {
      sig = parseFloat(match[1]);
      exp = parseInt(match[2]);
      if (exp >= 0) {
        return false;
      } else if (exp <= -3) {
        return true;
      } else {
        return sig * Math.pow(10, exp) <= 0.05;
      }
    }
    return true;
  }
  var pspm, preview, c;
  row.data_motif = motif;
  row.data_ordinal = ordinal;
  if (!ev_sig(motif["evalue"])) {
    row.style.opacity = 0.4;
  }
  pspm = new Pspm(motif["pwm"]);
  add_text_cell(row, "" + ordinal + ".", "motif_ordinal");
  if (motif["preview_logo"]) {
    preview = motif["preview_logo"];
  } else {
    preview = make_logo(alphabet, pspm);
    motif["preview_logo"] = preview;
  }
  add_cell(row, preview, "motif_logo");
  add_text_cell(row, motif["evalue"], "motif_evalue");
  add_text_cell(row, motif["nsites"], "motif_nsites");
  add_text_cell(row, motif["len"], "motif_width");
  add_cell(row, make_sym_btn("\u21A7", "Show more information.", 
        action_show_more), "motif_more");
  add_cell(row, make_sym_btn("\u21E2", 
        "Submit the motif to another MEME Suite program.", action_show_submit), 
      "motif_submit");
  add_cell(row, make_sym_btn("\u27F1", "Download the motif in various forms.", 
        action_show_download), "motif_download");
  if (colw) {
    for (c = 0; c < row.cells.length; c++) {
      row.cells[c].style.minWidth = colw[c] + "px";
    }
  }
}

function make_motifs_table(alphabet, start_ordinal, motifs, colw) {
  var i, j;
  var tbl, thead, tbody, row, preview;
  var motif, pspm;

  tbl = document.createElement("table");
  
  thead = document.createElement("thead");
  tbl.appendChild(thead);
  tbody = document.createElement("tbody");
  tbl.appendChild(tbody);

  row = thead.insertRow(thead.rows.length);
  add_text_header_cell(row, "", "", "motif_ordinal");
  add_text_header_cell(row, "Logo", "", "motif_logo");
  add_text_header_cell(row, "E-value", "pop_ev", "motif_evalue");
  add_text_header_cell(row, "Sites", "pop_sites", "motif_nsites");
  add_text_header_cell(row, "Width", "pop_width", "motif_width");
  add_text_header_cell(row, "More", "pop_more", "motif_more");
  add_text_header_cell(row, "Submit", "pop_submit", "motif_submit");
  add_text_header_cell(row, "Download", "pop_download", "motif_download");


  for (i = 0; i < motifs.length; i++) {
    row = tbody.insertRow(tbody.rows.length);
    make_motif_table_entry(row, alphabet, start_ordinal + i, motifs[i], colw);
  }

  return tbl;
}

function make_expanded_motif(alphabet, ordinal, motif, less_x, submit_x, download_x) {
  "use strict";
  var box, pspm, logo_box, large_logo, large_logo_rc, tab_logo, tab_logo_rc, offset;

  box = clone_template("tmpl_motif_expanded");
  box.data_motif = motif;
  box.data_ordinal = ordinal;

  pspm = new Pspm(motif["pwm"]);
  if (typeof motif["rc"] !== "boolean") {
    motif["rc"] = false;
  }
  if (motif["large_logo"]) {
    large_logo = motif["large_logo"];
    large_logo_rc = motif["large_logo_rc"];
  } else {
    large_logo = make_large_logo(alphabet, pspm, false, 0);
    motif["large_logo"] = large_logo;
    large_logo_rc = make_large_logo(alphabet, pspm, true, 0, "logo_rc");
    motif["large_logo_rc"] = large_logo_rc;
  }
  logo_box = find_child(box, "tvar_logo");
  logo_box.appendChild(large_logo);
  logo_box.appendChild(large_logo_rc);
  toggle_class(logo_box, "show_rc_logo", motif["rc"]);

  tab_logo = find_child(box, "tvar_tab");
  tab_logo_rc = find_child(box, "tvar_tab_rc");

  toggle_class(tab_logo, "activeTab", !motif["rc"]);
  toggle_class(tab_logo_rc, "activeTab", motif["rc"]);

  tab_logo.addEventListener('click', action_tab_standard, false);
  tab_logo_rc.addEventListener('click', action_tab_rc, false);

  set_tvar(box, "tvar_ordinal", ordinal); 
  set_tvar(box, "tvar_evalue", motif["evalue"]);
  set_tvar(box, "tvar_width", motif["len"]);
  set_tvar(box, "tvar_site_count", motif["nsites"]);
  set_tvar(box, "tvar_llr", motif["llr"]);
  set_tvar(box, "tvar_ic", motif["ic"]);
  set_tvar(box, "tvar_re", motif["re"]);
  set_tvar(box, "tvar_bt", motif["bt"]);
  set_tvar(box, "tvar_sites", make_sites(motif));

  offset = 32; // 1* 5px padding + 2 * 10px padding + 2 * 2px border + 3px ??

  find_child(box, "tvar_less").style.left = (less_x - offset) + "px";
  find_child(box, "tvar_submit").style.left = (submit_x - offset) + "px";
  find_child(box, "tvar_download").style.left = (download_x - offset) + "px";
  return box;
}


/*
 *
 */
function make_motifs() {
  "use strict";
  function pixel_value(str_in) {
    "use strict";
    var px_re, match;
    px_re = /^(\d+)px$/;
    if (match = px_re.exec(str_in)) {
      return parseInt(match[1], 10);
    }
    return 0;
  }
  var container, alphabet, tbl;
  var colw, r, row, c, cell, cell_style, pad_left, pad_right;
  container = $("motifs");
  container.innerHTML = ""; // clear content

  // make the motifs table
  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);
  tbl = make_motifs_table(alphabet, 1, data["motifs"]);
  container.appendChild(tbl);

  // measure table column widths
  colw = [];
  row = tbl.tBodies[0].rows[0];
  for (c = 0; c < row.cells.length; c++) {
    var padLeft, padRight;
    cell = row.cells[c];
    cell_style = window.getComputedStyle(cell, null);
    pad_left = pixel_value(cell_style.getPropertyValue("padding-left"));
    pad_right = pixel_value(cell_style.getPropertyValue("padding-right"));
    colw[c] = cell.clientWidth - pad_left - pad_right;
    if (typeof colw[c] !== "number" || colw[c] < 0) {
      colw[c] = 1;
    }
  }

  // set minimum table column widths on each row so later when we remove rows it still aligns
  for (r = 0; r < tbl.tBodies[0].rows.length; r++) {
    row = tbl.tBodies[0].rows[r];
    for (c = 0; c < row.cells.length; c++) {
      row.cells[c].style.minWidth = colw[c] + "px";
    }
  }

  // store the table column widths so we can create rows latter with the same minimums
  container.data_colw = colw;

  // calculate the x offset for the buttons
  row = tbl.tBodies[0].rows[0];
  container.data_more_x = coords(find_child(find_child(row, "motif_more"), "sym_btn"))[0];
  container.data_submit_x = coords(find_child(find_child(row, "motif_submit"), "sym_btn"))[0];
  container.data_download_x = coords(find_child(find_child(row, "motif_download"), "sym_btn"))[0];

  draw_on_screen();
}

function make_seq(alphabet, seq) {
  var i, j, letter, lbox, sbox;
  sbox = document.createElement("span");
  for (i = 0; i < seq.length; i = j) {
    letter = seq.charAt(i);
    for (j = i+1; j < seq.length; j++) {
      if (seq.charAt(j) !== letter) {
        break;
      }
    }
    lbox = document.createElement("span");
    lbox.style.color = alphabet.get_colour(alphabet.get_index(letter));
    lbox.appendChild(document.createTextNode(seq.substring(i, j)));
    sbox.appendChild(lbox);
  }
  return sbox;
}

function append_site_entries(tbody, motif, site_index, count) {
  "use strict";
  var i, end;
  var alphabet, sites, site, sequences, sequence;
  var rbody;
  if (typeof count !== "number") {
    count = 20;
  }
  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);
  sequences = data["sequence_db"]["sequences"];
  sites = motif["sites"];
  end = Math.min(site_index + count, sites.length);
  for (i = site_index; i < end; i++) {
    site = sites[i];
    sequence = sequences[site["seq"]];

    rbody = tbody.insertRow(tbody.rows.length);
    add_text_cell(rbody, sequence["name"], "site_name");
    add_text_cell(rbody, site["rc"] ? "-" : "+", "site_strand");
    add_text_cell(rbody, site["pos"] + 1, "site_start");
    add_text_cell(rbody, site["pvalue"].toExponential(2), "site_pvalue");
    add_text_cell(rbody, site["lflank"], "site_lflank");
    add_cell(rbody, make_seq(alphabet, site["match"]), "site_seq");
    add_text_cell(rbody, site["rflank"], "site_rflank");
  }
  return i;
}

function make_site_entries() {
  "use strict";
  var region;
  region = this;
  if (region.data_site_index >= region.data_motif["sites"].length) {
    // all sites created
    region.removeEventListener('scroll', make_site_entries, false);
    return;
  }
  // if there's still 100 pixels to scroll than don't do anything yet
  if (region.scrollHeight - (region.scrollTop + region.offsetHeight) > 100) {
    return;
  }

  region.data_site_index = append_site_entries(
      find_child(region, "sites_tbl").tBodies[0], 
      region.data_motif, region.data_site_index, 20
    ); 
}

function make_sites(motif) {
  "use strict";
  function add_site_header(row, title, nopad, help_topic) {
    var div, divcp, th;
    th = document.createElement("th");
    div = document.createElement("div");
    div.className = "sites_th_inner";
    if (typeof title !== "object") {
      title = document.createTextNode("" + title);
    }
    div.appendChild(title);
    if (help_topic) div.appendChild(help_button(help_topic));
    divcp = div.cloneNode(true);
    divcp.className = "sites_th_hidden";
    th.appendChild(div);
    th.appendChild(divcp);
    if (nopad) {
      th.className = "nopad";
    }
    row.appendChild(th);
  }
  var outer_tbl, inner_tbl, tbl, thead, tbody, rhead;

  outer_tbl = document.createElement("div");
  outer_tbl.className = "sites_outer";

  inner_tbl = document.createElement("div");
  inner_tbl.className = "sites_inner";
  outer_tbl.appendChild(inner_tbl);

  tbl = document.createElement("table");
  tbl.className = "sites_tbl";
  inner_tbl.appendChild(tbl);

  thead = document.createElement("thead");
  tbl.appendChild(thead);
  tbody = document.createElement("tbody");
  tbl.appendChild(tbody);

  rhead = thead.insertRow(thead.rows.length);
  add_site_header(rhead, "Name", true);
  add_site_header(rhead, "Strand");
  add_site_header(rhead, "Start");
  var pv_text = document.createElement("span");
  var pv_italic_text = document.createElement("span");
  pv_italic_text.appendChild(document.createTextNode("p"));
  pv_italic_text.style.fontStyle = "italic";
  pv_text.appendChild(pv_italic_text);
  pv_text.appendChild(document.createTextNode("-value"));
  add_site_header(rhead, pv_text);
  add_site_header(rhead, "");
  add_site_header(rhead, "Sites", true);
  add_site_header(rhead, "");

  inner_tbl.data_motif = motif;
  inner_tbl.data_site_index = append_site_entries(tbody, motif, 0, 20);
  if (inner_tbl.data_site_index < motif["sites"].length) {
    inner_tbl.addEventListener('scroll', make_site_entries, false);
  }
  return outer_tbl;
}

function measure_cols(row) {
  var c, colw;
  colw = [];
  for (c = 0; c < row.cells.length; c++) {
    colw[c] = row.cells[c].offsetWidth;
  }
  return colw;
}


function clone_template(template) {
  var node;
  node = $(template).cloneNode(true);
  toggle_class(node, "template", false);
  node.id = "";
  return node;
}

function set_tvar(template, tvar, value) {
  var node;
  node = find_child(template, tvar);
  if (node === null) {
    throw new Error("Template does not contain variable " + tvar);
  }
  node.innerHTML = "";
  if (typeof value !== "object") {
    node.appendChild(document.createTextNode(value));
  } else {
    node.appendChild(value);
  }
}


function rc_seq(seq) {
  var i, letters, mapping, comp;
  // ACGT MKRY BDHV becomes TGCA KMYR VHDB;
  mapping = {
    "A":"T", "C":"G", "G":"C", "T":"A",
    "M":"K", "K":"M", "R":"Y", "Y":"R",
    "B":"V", "D":"H", "H":"D", "V":"B"
  };
  letters = seq.toUpperCase().split("");
  for (i = 0; i < letters.length; i++) {
    comp = mapping[letters[i]];
    if (comp) {
      letters[i] = comp;
    }
  }
  return letters.reverse().join("");
}

function scan_popup(e) {
  "use strict";
  var pop, xy, padding, edge_padding, pop_left, pop_top, page_width;
  var lflank, match, rflank, pspm;
  if (!e) var e = window.event;
  pop = scan_popup.pop;
  if (e.type === "mouseover") {
    toggle_class(this.data_block, "active", 1);
    if (pop) return;
    pop = clone_template("tmpl_scan_info");
    pspm = new Pspm(this.data_motif["pwm"]);
    if (this.data_site["rc"]) { // must be dna
      pspm.reverse_complement(this.data_alphabet);
    }
    set_tvar(pop, "tvar_logo", make_small_logo(this.data_alphabet, pspm));
    set_tvar(pop, "tvar_motif", this.data_motif["id"]);
    set_tvar(pop, "tvar_pvalue", this.data_site["pvalue"].toExponential(2));
    set_tvar(pop, "tvar_start", this.data_site["pos"] + 1);
    set_tvar(pop, "tvar_end", this.data_site["pos"] + this.data_motif["len"]);

    document.body.appendChild(pop);
    position_popup(this.data_block, pop);
    scan_popup.pop = pop;
  } else if (e.type === "mouseout") {
    toggle_class(this.data_block, "active", 0);
    if (pop) {
      pop.parentNode.removeChild(pop);
      scan_popup.pop = null;
    }
  }
}

function block_popup(e) {
  "use strict";
  var pop, xy, padding, edge_padding, pop_left, pop_top, page_width;
  var lflank, match, rflank, pspm;
  if (!e) var e = window.event;
  pop = block_popup.pop;
  if (e.type === "mouseover") {
    if (pop) return;
    pop = clone_template("tmpl_block_info");
    pspm = new Pspm(this.data_motif["pwm"]);
    if (this.data_site["rc"]) { // must be dna
      pspm.reverse_complement(this.data_alphabet);
      lflank = rc_seq(this.data_site["rflank"]);
      match = rc_seq(this.data_site["match"]);
      rflank = rc_seq(this.data_site["lflank"]);
    } else {
      lflank = this.data_site["lflank"];
      match = this.data_site["match"];
      rflank = this.data_site["rflank"];
    }
    set_tvar(pop, "tvar_logo_pad", lflank);
    set_tvar(pop, "tvar_logo", make_small_logo(this.data_alphabet, pspm));
    set_tvar(pop, "tvar_lflank", lflank);
    set_tvar(pop, "tvar_match", make_seq(this.data_alphabet, match));
    set_tvar(pop, "tvar_rflank", rflank);
    set_tvar(pop, "tvar_motif", this.data_motif["id"]);
    set_tvar(pop, "tvar_pvalue", this.data_site["pvalue"].toExponential(2));
    set_tvar(pop, "tvar_start", this.data_site["pos"] + 1);
    set_tvar(pop, "tvar_end", this.data_site["pos"] + this.data_motif["len"]);

    document.body.appendChild(pop);
    position_popup(this.data_block, pop);
    block_popup.pop = pop;
  } else if (e.type === "mouseout") {
    if (pop) {
      pop.parentNode.removeChild(pop);
      block_popup.pop = null;
    }
  }
}

function make_block(block_container, max_pvalue, max_block_height, max_seq_len,
    alphabet, sequence, site, is_scanned_site) {
  "use strict";
  var motif;
  var block_height, block, block_region;
  motif = data["motifs"][site["motif"]];
  // calculate the height of the block
  block_height = (site["pvalue"] < max_pvalue ? max_block_height : 
      (Math.log(site["pvalue"]) / Math.log(max_pvalue)) * max_block_height);
  // create a block to represent the motif
  block = document.createElement("div");
  block.className = "block_motif" + (is_scanned_site ? " scanned_site" : "");
  block.style.left = ((site["pos"] / max_seq_len) * 100) + "%";
  block.style.top = (!site["rc"] ? max_block_height - block_height : 
      max_block_height + 1) + "px";
  block.style.width = ((motif["len"] / max_seq_len) * 100) + "%";
  block.style.height = block_height + "px";
  block.style.backgroundColor = motif["colour"];
  // add to container
  block_container.appendChild(block);
  // create a larger region to detect mouseover for the block
  block_region = document.createElement("div");
  block_region.className = "block_region";
  if (is_scanned_site) {
    // reduce z-index so it doesn't take priority
    block_region.style.zIndex = 6;
    block_region.className += " scanned_site";
  }
  block_region.style.left = block.style.left;
  block_region.style.width = block.style.width;
  // store related data
  block_region.data_block = block;
  block_region.data_alphabet = alphabet;
  block_region.data_sequence = sequence;
  block_region.data_motif = motif;
  block_region.data_site = site;
  // activate mouse over detection
  if (is_scanned_site) {
    block_region.onmouseover = scan_popup;
    block_region.onmouseout = scan_popup;
  } else {
    block_region.onmouseover = block_popup;
    block_region.onmouseout = block_popup;
  }
  // add to container
  block_container.appendChild(block_region);
}

function seqs_display_change() {
  "use strict";
  var block_container;
  block_container = $("blocks");
  if ($("rdo_all_seqs").checked) {
    toggle_class(block_container, "hide_empty_seqs", false);
    toggle_class(block_container, "hide_only_scan", false);
  } else if ($("rdo_sites_and_scan").checked) {
    toggle_class(block_container, "hide_empty_seqs", true);
    toggle_class(block_container, "hide_only_scan", false);
  } else if ($("rdo_sites_only").checked) {
    toggle_class(block_container, "hide_empty_seqs", true);
    toggle_class(block_container, "hide_only_scan", true);
  }
}

function make_block_diagram() {
  "use strict";
  function seqs_first_cmp(a, b) {
    "use strict";
    if (a["seq"] !== b["seq"]) {
      return a["seq"] - b["seq"];
    } else if (a["pos"] !== b["pos"]) {
      return b["pos"] - a["pos"];
    } else if (a["rc"] !== b["rc"]) {
      return a["rc"] ? 1 : -1;
    } else if (a["motif"] !== b["motif"]) {
      return b["motif"] - a["motif"];
    } else {
      return b["pvalue"] - a["pvalue"];
    }
  }
  var container = $("blocks");
  var rdo_sites_only, lbl_sites_only;
  var rdo_sites_and_scan, lbl_sites_and_scan;
  var rdo_all_seqs, lbl_all_seqs;
  var tbl1, tbl2, thead, tbody, rhead, rbody;
  var alphabet, sequences, sequence, motifs, all_sites, sites, site;
  var scans, scan, scan_sites, seq, site_num, has_site, scroll_container, page;
  var block_container, block_rule, block_plus, block_minus, block, block_region;
  var i, j, k, max_seq_len, max_pvalue, max_block_height, impact, colw;

  max_pvalue = 1e-10;
  max_block_height = 12;
  container.innerHTML = "";

  rdo_sites_only = document.createElement("input");
  rdo_sites_only.type = "radio";
  rdo_sites_only.name = "seqs_display";
  rdo_sites_only.id = "rdo_sites_only";
  rdo_sites_only.value = 1;
  rdo_sites_only.checked = true;
  rdo_sites_only.onclick = seqs_display_change;
  lbl_sites_only = document.createElement("Label");
  lbl_sites_only.appendChild(document.createTextNode("Only Motif Sites"));
  lbl_sites_only.htmlFor = "rdo_sites_only";
  container.appendChild(rdo_sites_only);
  container.appendChild(lbl_sites_only);

  rdo_sites_and_scan = document.createElement("input");
  rdo_sites_and_scan.type = "radio";
  rdo_sites_and_scan.name = "seqs_display";
  rdo_sites_and_scan.id = "rdo_sites_and_scan";
  rdo_sites_and_scan.value = 2;
  rdo_sites_and_scan.onclick = seqs_display_change;
  lbl_sites_and_scan = document.createElement("Label");
  lbl_sites_and_scan.appendChild(document.createTextNode("Motif Sites/Scan"));
  lbl_sites_and_scan.htmlFor = "rdo_sites_and_scan";
  container.appendChild(rdo_sites_and_scan);
  container.appendChild(lbl_sites_and_scan);

  rdo_all_seqs = document.createElement("input");
  rdo_all_seqs.type = "radio";
  rdo_all_seqs.name = "seqs_display";
  rdo_all_seqs.id = "rdo_all_seqs";
  rdo_all_seqs.value = 3;
  rdo_all_seqs.onclick = seqs_display_change;
  lbl_all_seqs = document.createElement("Label");
  lbl_all_seqs.appendChild(document.createTextNode("All Sequences"));
  lbl_all_seqs.htmlFor = "rdo_all_seqs";
  container.appendChild(rdo_all_seqs);
  container.appendChild(lbl_all_seqs);


  tbl1 = document.createElement("table");
  container.appendChild(tbl1);

  thead = document.createElement("thead");
  tbl1.appendChild(thead);

  rhead = thead.insertRow(thead.rows.length);
  add_text_header_cell(rhead, "", null, "blockdiag_num");
  add_text_header_cell(rhead, "Name", null, "blockdiag_name");
  add_text_header_cell(rhead, "p-value", null, "blockdiag_pvalue");
  add_text_header_cell(rhead, "Motif Location");


  page = (document.compatMode === "CSS1Compat") ? document.documentElement : document.body;
  scroll_container = document.createElement("div");
  scroll_container.id = "blocks_scroll";
  scroll_container.style.paddingRight = "20px";
  scroll_container.style.maxHeight = Math.max(page.clientHeight - 100, 100) + "px";
  scroll_container.style.overflowY = "auto";
  container.appendChild(scroll_container);

  tbl2 = document.createElement("table");
  scroll_container.appendChild(tbl2);

  tbody = document.createElement("tbody");
  tbl2.appendChild(tbody);

  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);
  sequences = data["sequence_db"]["sequences"];
  scans = data["scan"];
  max_seq_len = 1;
  for (i = 0; i < sequences.length; i++) {
    sequence = sequences[i];
    if (max_seq_len < sequence["length"]) {
      max_seq_len = sequence["length"];
    }
  }
  motifs = data["motifs"];
  all_sites = [];
  for (i = 0; i < motifs.length; i++) {
    all_sites.push(motifs[i]["sites"]);
  }
  sites = [].concat.apply([], all_sites).sort(seqs_first_cmp);
  for (seq = 0, site_num = 0; seq < sequences.length; seq++) { //i = 0, j = 1; i < sites.length; i = j) {
    // get the sequence
    sequence = sequences[seq];
    // get the scan for the sequence
    scan = scans[seq];
    scan_sites = scan["sites"];
    // make the containers for the block diagram
    block_container = document.createElement("div");
    block_container.className = "block_container";

    block_plus = document.createElement("div");
    block_plus.appendChild(document.createTextNode("+"));
    block_plus.className = "block_plus_sym";
    block_container.appendChild(block_plus);

    block_minus = document.createElement("div");
    block_minus.appendChild(document.createTextNode("-"));
    block_minus.className = "block_minus_sym";
    block_container.appendChild(block_minus);
    
    block_rule = document.createElement("div");
    block_rule.className = "block_rule";
    block_rule.style.width = ((sequence["length"] / max_seq_len) * 100) + "%";
    block_container.appendChild(block_rule);


    // look ahead to see how many sites are on this sequence
    has_site = false;
    for (; site_num < sites.length; site_num++) {
      site = sites[site_num];
      if (site["seq"] !== seq) {
        break;
      }
      has_site = true;
      make_block(block_container, max_pvalue, max_block_height, max_seq_len,
          alphabet, sequence, site, false);
    }

    // create blocks for the scanned sites
    for (i = 0; i < scan_sites.length; i++) {
      site = scan_sites[i];
      make_block(block_container, max_pvalue, max_block_height, max_seq_len,
          alphabet, sequence, site, true);
    }
    
    // create a row for the sequence
    rbody = tbody.insertRow(tbody.rows.length);
    toggle_class(rbody, "empty_seq", !has_site && scan_sites.length == 0);
    toggle_class(rbody, "only_scan", scan_sites.length > 0 && !has_site);
    add_text_cell(rbody, (seq + 1) + ".", "blockdiag_num");
    add_text_cell(rbody, sequence["name"], "blockdiag_name");
    add_text_cell(rbody, scan["pvalue"].toExponential(2), "blockdiag_pvalue");
    add_cell(rbody, block_container, "block_td"); 
  }

  // set the table body to have minimum widths as wide as the titles
  rbody = tbl2.rows[0];
  colw = measure_cols(rhead);
  for (var c = 0; c < 4; c++) {
    if (typeof colw[c] === "number" && colw[c] > 0) {
      rbody.cells[c].style.minWidth = colw[c] + "px";
    }
  }
  // make the tables expand to fill the avaliable space
  tbl1.style.width = "100%";
  rbody.cells[3].style.width = "99%";
  tbl2.style.width = "100%";
  // make the title columns match the widths of the body columns
  // note that the last column is left unfixed
  for (var c = 0; c < 3; c++) {
    if (colw[c] > 0) {
      rhead.cells[c].style.width = rbody.cells[c].offsetWidth + "px";
    }
  }

  toggle_class(container, "hide_empty_seqs", true);
  toggle_class(container, "hide_only_scan", true);
}

/*
 * post_load_setup
 *
 * Run when the page has loaded, or been reloaded.
 */
function post_load_setup() {
  update_scroll_pad();
  make_motifs();
  if (data["motifs"].length > 0) {
    make_block_diagram();
  }
}


/*
 * action_show_more
 *
 * Show more information on the motif.
 */
function action_show_more() {
  var node, tr, tbody, table, container, alphabet, motif, ordinal;
  var expanded_motif;
  // get the alphabet
  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);
  // find the row that contains the cell
  node = this;
  do {
    if (node.tagName === "TR") break;
  } while (node = node.parentNode);
  if (!node) throw new Error("Expected to find row!?");
  tr = node;
  // get info
  motif = tr.data_motif;
  ordinal = tr.data_ordinal;
  // find tbody
  do {
    if (node.tagName === "TBODY") break;
  } while (node = node.parentNode);
  if (!node) throw new Error("Expected to find tbody!?");
  tbody = node;
  // find table
  do {
    if (node.tagName === "TABLE") break;
  } while (node = node.parentNode);
  if (!node) throw new Error("Expected to find table!?");
  table = node;
  // find container
  container = node.parentNode;
  // make a expanded motif
  motif["expanded"] = true;
  expanded_motif = make_expanded_motif(alphabet, ordinal, motif, 
      container.data_more_x, container.data_submit_x, container.data_download_x);
  // now determine how to place it
  if (tbody.rows.length === 1) {
    // only us in the table so the table can be replaced
    container.replaceChild(expanded_motif, table);
  } else if (tbody.rows[0] === tr) {
    // first row, so remove and insert an expanded motif before
    table.deleteRow(tr.rowIndex);
    container.insertBefore(expanded_motif, table);
  } else if (tbody.rows[tbody.rows.length -1] === tr) {
    // last row, so remove and insert an expanded motif after
    table.deleteRow(tr.rowIndex);
    container.insertBefore(expanded_motif, table.nextSibling);
  } else {
    var table2, tbody2;
    table2 = table.cloneNode(false);
    table2.appendChild(table.tHead.cloneNode(true));
    tbody2 = table.tBodies[0].cloneNode(false);
    table2.appendChild(tbody2);
    container.insertBefore(table2, table.nextSibling);
    for (i = tbody.rows.length - 1; i >= 0; i--) {
      row = tbody.rows[i];
      row.parentNode.removeChild(row);
      if (row === tr) {
        break;
      }
      tbody2.insertBefore(row, tbody2.rows[0]);
    }
    container.insertBefore(expanded_motif, table2);
  }
}

/*
 * action_show_less
 *
 * Show less information on the motif.
 */
function action_show_less(btn) {
  var expanded_motif, container, motif, ordinal, colw;
  var tbody, tbody2, row, table_before, table_after;
  // get the alphabet
  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);
  // find expanded motif
  expanded_motif = find_parent(btn, "expanded_motif");
  if (!expanded_motif) throw new Error("Expected expanded motif.");
  // find the container
  container = expanded_motif.parentNode;
  // get data
  motif = expanded_motif.data_motif;
  ordinal = expanded_motif.data_ordinal;
  colw = container.data_colw;
  // get the table before
  table_before = expanded_motif.previousSibling;
  if (table_before && table_before.tagName !== "TABLE") {
    table_before = null;
  }
  // get the table after
  table_after = expanded_motif.nextSibling;
  if (table_after && table_after.tagName !== "TABLE") {
    table_after = null;
  }
  // see if there is a table below or above that we can put this in.
  // if there is a table both below and above then add this motif and
  // all ones below to the above table
  motif["expanded"] = false;
  if (table_before && table_after) {
    tbody = table_before.tBodies[0];
    row = tbody.insertRow(tbody.rows.length);
    make_motif_table_entry(row, alphabet, ordinal, motif, colw);
    container.removeChild(expanded_motif);
    tbody2 = table_after.tBodies[0];
    while (tbody2.rows.length > 0) {
      row = tbody2.rows[0];
      row.parentNode.removeChild(row);
      tbody.appendChild(row);
    }
    container.removeChild(table_after);
  } else if (table_before) {
    tbody = table_before.tBodies[0];
    row = tbody.insertRow(tbody.rows.length);
    make_motif_table_entry(row, alphabet, ordinal, motif, colw);
    container.removeChild(expanded_motif);
  } else if (table_after) {
    tbody = table_after.tBodies[0];
    row = tbody.insertRow(0);
    make_motif_table_entry(row, alphabet, ordinal, motif, colw);
    container.removeChild(expanded_motif);
  } else {
    //no table above or below!
    // make a new table
    container.replaceChild(make_motifs_table(alphabet, ordinal, [motif], colw), expanded_motif);
  }

}

function action_show_submit() {
  alert("Show Submit");
}

function action_show_download() {
  alert("Show Download");
}

function action_tab_standard() {
  var box, logo_box, tab_st, tab_rc;
  box = find_parent(this, "expanded_motif");
  logo_box = find_child(box, "tvar_logo");
  tab_st = find_child(box, "tvar_tab");
  tab_rc = find_child(box, "tvar_tab_rc");
  box.data_motif["rc"] = false;
  toggle_class(logo_box, "show_rc_logo", false);
  toggle_class(tab_st, "activeTab", true);
  toggle_class(tab_rc, "activeTab", false);
}

function action_tab_rc() {
  var box, logo_box, tab_st, tab_rc;
  box = find_parent(this, "expanded_motif");
  logo_box = find_child(box, "tvar_logo");
  tab_st = find_child(box, "tvar_tab");
  tab_rc = find_child(box, "tvar_tab_rc");
  box.data_motif["rc"] = true;
  toggle_class(logo_box, "show_rc_logo", true);
  toggle_class(tab_st, "activeTab", false);
  toggle_class(tab_rc, "activeTab", true);
}

/*
 * page_loaded
 *
 * Called when the page has loaded for the first time.
 */
function page_loaded() {
  post_load_setup();
}

/*
 * page_loaded
 *
 * Called when a cached page is reshown.
 */
function page_shown(e) {
  if (e.persisted) post_load_setup();
}

/*
 * page_loaded
 *
 * Called when the page is resized
 */
function page_resized() {
  var page, blocks_scroll;
  update_scroll_pad();
  page = (document.compatMode === "CSS1Compat") ? document.documentElement : document.body;
  blocks_scroll = $("blocks_scroll");
  if (blocks_scroll) {
    blocks_scroll.style.maxHeight = Math.max(page.clientHeight - 100, 100) + "px";
  }
}

/*
 * pre_load_setup
 *
 * Run before the page is displayed
 */
function pre_load_setup() {
  var hue, sat, light, step, jump, pos, cycle;
  var i, j, motifs, motif, sites, site;
  motifs = data["motifs"];
  // use hsl colours
  hue = 0; //red
  sat = 100;
  light = 50;
  step = 360.0 / motifs.length;
  // as the original motifs are expected to occur more we want to ensure
  // maximum hue separation
  jump = Math.max(1, Math.round(((Math.E / Math.PI) * 180) / step));
  pos = 0;
  cycle = [];
  for (i = 0; i < motifs.length; i++) {
    motif = motifs[i];
    // give the motif a colour
    motif["colour"] = "hsl(" + ((hue + step * pos) % 360) + ", " + sat + "%, " + light + "%)";
    // record the current colour as used
    cycle[pos] = true;
    // jump to the next color closest to e around the circle
    pos += jump;
    // find the next unused colour
    while (cycle[pos]) {
      pos = (pos + 1) % motifs.length;
    }
    // record the motif index for each of the sites
    sites = motif["sites"];
    for (j = 0; j < sites.length; j++) {
      site = sites[j];
      site["motif"] = i;
    }
  }
}
pre_load_setup();
