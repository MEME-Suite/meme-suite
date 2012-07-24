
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
  canvas.height = 90;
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

/*
 *
 */
function make_motifs() {
  var container, tbl, thead, tbody, rhead, rbody, motifs, i, motif, alphabet, pspm;
  container = $("motifs");
  container.innerHTML = ""; // clear content

  tbl = document.createElement("table");
  container.appendChild(tbl);
  
  thead = document.createElement("thead");
  tbl.appendChild(thead);
  tbody = document.createElement("tbody");
  tbl.appendChild(tbody);

  rhead = thead.insertRow(thead.rows.length);
  add_text_header_cell(rhead, "");
  add_text_header_cell(rhead, "Logo");
  add_text_header_cell(rhead, "E-value", "pop_ev");
  add_text_header_cell(rhead, "More", "pop_more");

  motifs = data["motifs"];
  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);

  for (i = 0; i < motifs.length; i++) {
    motif = motifs[i];
    pspm = new Pspm(motif["pwm"]);
    rbody = tbody.insertRow(tbody.rows.length);
    add_text_cell(rbody, "" + (i+1) + ".");
    add_cell(rbody, make_logo(alphabet, pspm));
    add_text_cell(rbody, motif["evalue"]);
    add_text_cell(rbody, "");
  }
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


function make_some_sites(alphabet, sequences, motif, sites, tbl1, tbl2, colw, tbody, site_index) {
  "use strict";
  var i, i_end, c;
  var site, sequence;
  var rbody;
  i_end = Math.min(sites.length, site_index + 20);
  for (i = site_index; i < i_end; i++) {
    site = sites[i];
    sequence = sequences[site["seq"]];

    rbody = tbody.insertRow(tbody.rows.length);
    add_text_cell(rbody, sequence["name"], "strand_name");
    add_text_cell(rbody, site["rc"] ? "-" : "+", "strand_side");
    add_text_cell(rbody, site["pos"] + 1, "strand_start");
    add_text_cell(rbody, site["pvalue"].toExponential(2), "strand_pvalue");
    add_text_cell(rbody, site["lflank"], "strand_lflank");
    add_cell(rbody, make_seq(alphabet, site["match"]), "strand_seq");
    add_text_cell(rbody, site["rflank"], "strand_rflank");
    for (c = 0; c < rbody.cells.length; c++) {
      rbody.cells[c].style.minWidth = colw[c] + "px";
    }
  }
  sync_table_header(tbl1, tbl2);
  if (i_end < sites.length) {
    // after a short delay, make more sites
    window.setTimeout(make_some_sites, 100, alphabet, sequences, motif, sites, tbl1, tbl2, colw, tbody, i_end);
  }
}

function measure_cols(row) {
  var c, colw;
  colw = [];
  for (c = 0; c < row.cells.length; c++) {
    colw[c] = row.cells[c].offsetWidth;
  }
  return colw;
}

/*
 */
function make_sites(container, motif) {
  "use strict";
  //var canvas, ctx, diagram, ruler;
  var scroll;
  var tbl1, tbl2, thead, tbody, rhead, rbody;
  var sequences, sequence, sites, site;
  var alphabet, i;
  container.innerHTML = ""; // clear content


  tbl1 = document.createElement("table");
  container.appendChild(tbl1);

  thead = document.createElement("thead");
  tbl1.appendChild(thead);

  rhead = thead.insertRow(thead.rows.length);
  add_text_header_cell(rhead, "Name");
  add_text_header_cell(rhead, "Strand");
  add_text_header_cell(rhead, "Start");
  add_text_header_cell(rhead, "p-value");
  add_text_header_cell(rhead, "");
  add_text_header_cell(rhead, "Sites");
  add_text_header_cell(rhead, "");

  var colw = measure_cols(rhead);

  scroll = document.createElement("span");
  scroll.style.display = "inline-block";
  scroll.style.maxHeight = "500px";
  scroll.style.overflowY = "auto";
  scroll.style.overflowX = "hidden";
  scroll.padding = "10px";
  container.appendChild(scroll);

  tbl2 = document.createElement("table");
  scroll.appendChild(tbl2);

  tbody = document.createElement("tbody");
  tbl2.appendChild(tbody);

  alphabet = new Alphabet(data["alphabet"]["symbols"], data["alphabet"]["freqs"]);
  sequences = data["sequence_db"]["sequences"];
  sites = motif["sites"];
  make_some_sites(alphabet, sequences, motif, sites, tbl1, tbl2, colw, tbody, 0);

  
  /*
  ruler = document.createElement('div');
  container.appendChild(ruler);

  canvas = document.createElement('canvas');
  canvas.style.border = "1px solid black";
  canvas.width = ruler.clientWidth;
  canvas.height = 30;
  container.appendChild(canvas);

  diagram = make_diagram(data["sequence_db"]["sequences"], data["motifs"], [0], [3759]);

  ctx = canvas.getContext('2d');
  diagram.get_seq(0).draw_blocks(ctx, canvas.width, canvas.height, 
      500, Math.log(5.74e-05) / Math.LN10);
  */
}
/*
function make_compressed_block_diagram() {
  "use strict";
  var i, container, canvas, ctx, ruler;
  var sequences, sequence, motifs, motif, sites, site;
  var line_top, line_length, block_left, block_length, max_len;
  container = $("blocks");

  ruler = document.createElement('div');
  container.appendChild(ruler);

  sequences = data["sequence_db"]["sequences"];
  max_len = 1;
  for (i = 0; i < sequences.length; i++) {
    sequence = sequences[i];
    if (sequence["length"] > max_len) {
      max_len = sequence["length"];
    }
  }
  motifs = data["motifs"];
  if (motifs.length > 0) {
    motif = motifs[0];
    sites = motif["sites"];

    canvas = document.createElement('canvas');
    canvas.width = ruler.clientWidth;
    canvas.height = (sites.length * 5) - 1;
    container.appendChild(canvas);

    ctx = canvas.getContext('2d');
    ctx.lineWidth = 3;

    for (i = 0; i < sites.length; i++) {
      site = sites[i];
      sequence = sequences[site["seq"]];
      line_top = 5*i + 2.5;
      line_length = canvas.width * (sequence["length"] / max_len);
      block_left = canvas.width * (site["pos"] / max_len);
      block_length = canvas.width * (motif["len"] / max_len);
      ctx.strokeStyle = "black";
      ctx.beginPath();
      ctx.moveTo(0, line_top);
      ctx.lineTo(line_length, line_top);
      ctx.stroke();
      ctx.strokeStyle = "red";
      ctx.beginPath();
      ctx.moveTo(block_left, line_top);
      ctx.lineTo(block_left + block_length, line_top);
      ctx.stroke();
    }
  }
}
*/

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
  var scans, scan, scan_sites, seq, site_num, has_site, scroll, page;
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
  add_text_header_cell(rhead, "Name", null, "blockdiag_name");
  add_text_header_cell(rhead, "p-value", null, "blockdiag_pvalue");
  add_text_header_cell(rhead, "Motif Location");
  colw = measure_cols(rhead);


  page = (document.compatMode === "CSS1Compat") ? document.documentElement : document.body;
  scroll = document.createElement("div");
  scroll.style.paddingRight = "20px";
  scroll.style.maxHeight = Math.max(page.clientHeight - 100, 100) + "px";
  scroll.style.overflowY = "auto";
  container.appendChild(scroll);

  tbl2 = document.createElement("table");
  scroll.appendChild(tbl2);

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
    add_text_cell(rbody, sequence["name"], "blockdiag_name");
    add_text_cell(rbody, scan["pvalue"].toExponential(2), "blockdiag_pvalue");
    add_cell(rbody, block_container, "block_td"); 
  }

  // measure the first two columns and fix their widths
  tbl2.rows[0].cells[0].style.minWidth = colw[0];
  tbl2.rows[0].cells[1].style.minWidth = colw[1];
  tbl2.rows[0].cells[2].style.minWidth = colw[2];

  colw = [];
  colw[0] = tbl2.rows[0].cells[0].offsetWidth;
  colw[1] = tbl2.rows[0].cells[1].offsetWidth;
  tbl2.rows[0].cells[0].style.width = colw[0] + "px";
  tbl2.rows[0].cells[1].style.width = colw[1] + "px";
  tbl2.style.width = "100%";
  tbl2.style.tableLayout = "fixed";
  thead.rows[0].cells[0].style.width = colw[0] + "px";
  thead.rows[0].cells[1].style.width = colw[1] + "px";
  tbl1.style.width = "100%";
  tbl1.style.tableLayout = "fixed";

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

function page_resized() {
  update_scroll_pad();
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
