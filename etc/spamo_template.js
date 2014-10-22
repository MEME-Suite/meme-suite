"use strict";

var alphabet = new Alphabet(data.alphabet, data.background);
var orient_list = [[0],[1],[2],[3],[0, 1], [0, 3], [1, 2], [2, 3], [0, 1, 2, 3]];
var MAX_INT = 9007199254740992;

var DelayLogoTask = function(logo, canvas) {
  "use strict";
  this.logo = logo;
  this.canvas = canvas;
};

DelayLogoTask.prototype.run = function () {
  "use strict";
  this.canvas.width = this.canvas.width; // clear canvas
  draw_logo_on_canvas(this.logo, this.canvas);
};

function make_download(link, content, mimetype, filename) {
  var blob = new Blob([content], {type: mimetype});
  var reader = new FileReader();
  reader.onloadend = function() {
    link.setAttribute("download", filename);
    link.href = reader.result;
  }
  reader.readAsDataURL(blob);
}

function make_logo(canvas, motif, rc) {
  var pspm;
  pspm = new Pspm(motif.pwm, motif.id, motif.ltrim, motif.rtrim, motif.nsites);
  if (rc) pspm.reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, 0);
  size_logo_on_canvas(logo, canvas);
  add_draw_task(canvas, new DelayLogoTask(logo, canvas));
  return canvas;
}

function make_pwm_logo(canvas, pwm, rc) {
  if (pwm == null) {
    canvas.style.visibility = "hidden";
    return;
  }
  var pspm;
  pspm = new Pspm(pwm, "");
  if (rc) pspm.reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, 0);
  canvas.width = canvas.width; // clear canvas
  size_logo_on_canvas(logo, canvas);
  canvas.style.visibility = "visible";
  add_draw_task(canvas, new DelayLogoTask(logo, canvas));
  return canvas;
}

function make_minimal_spacing_diagram(spacing) {
  "use strict";
  var i, j, canvas, ctx, entry, colours;
  var w, h, g;
  colours = ["#DDD", "#CCC", "#BBB", "#AAA", "#999", "#888", "#777", "#666",
          "#555", "#444", "#333", "#222", "#111", "#000"];
  w = 9;
  h = 2;
  g = 1;
  canvas = document.createElement("canvas");
  canvas.height = 9 * (h + g);
  canvas.width = data.options.bin_pvalue_calc_range * (w+g);
  ctx = canvas.getContext('2d');
  ctx.fillStyle = "#EEE";
  ctx.fillRect(0, 0, canvas.width, canvas.height); 
  ctx.fillStyle = "#000"
  for (i = 0; i < spacing.length; i++) {
    entry = spacing[i];
    ctx.fillStyle = (i != 0 ? 
        colours[
        Math.min(
          Math.max(
            0, 
            Math.round(-(Math.log(entry.pvalue)/Math.LN10))),
          colours.length - 1)
        ] :
        "red");
    ctx.fillRect(entry.bin * (w + g), entry.orient * (h + g), w, h);
  }
  return canvas;
}

function draw_overview_graph(canvas, primaryi, secondaryi, secondaryj, spacingi) {
  "use strict";
  var i, j, showing, nums, sa, sp, m, max_count, hl, spamo_graph, spacing, orients;
  if (typeof primaryi !== "number" || typeof secondaryi !== "number" || typeof secondaryj !== "number") {
    showing = canvas.getAttribute("data-showing");
    if (typeof showing !== "string" || !/^\d+,\d+,\d+$/.test(showing)) return;
    nums = canvas.getAttribute("data-showing").split(",").map(Number);
    primaryi = nums[0];
    secondaryi = nums[1];
    secondaryj = nums[2];
  } else {
    canvas.setAttribute("data-showing", "" + primaryi + "," + secondaryi + "," + secondaryj);
  }
  sa = data.primaries[primaryi].secondaries[secondaryi][secondaryj];
  sp = sa.spacings[spacingi];
  m = data.secondary_motifs[sa.idx];
  hl = [{},{},{},{}];
  // set blue highlights for all bins involved in a significant spacing
  for (i = 0; i < sa.spacings.length; i++) {
    spacing = sa.spacings[i];
    orients = orient_list[spacing.orient];
    for (j = 0; j < orients.length; j++) {
      hl[orients[j]][spacing.bin] = "pink";
    }
  }
  // set red highlight for all bins involved in the selected spacing
  orients = orient_list[sp.orient];
  for (j = 0; j < orients.length; j++) {
    hl[orients[j]][sp.bin] = "red";
  }

  max_count = Math.max.apply(null, sa.counts.map( function (list) { return Math.max.apply(null, list);} ));
  spamo_graph = new SpamoHistogram(data.options.margin, data.options.bin_size, max_count, m.len, sa.counts, hl);
  canvas.width = canvas.width;
  draw_spamo_on_canvas(spamo_graph, canvas);
}


function draw_sg_bars(ctx, metrics, counts, hl) {
  var i, bar_height;
  ctx.save();
  for (i = 0; i < counts.length; i++) {
    bar_height = Math.round(((counts[i] - metrics.y_min) / (metrics.y_max - metrics.y_min)) * metrics.bar_height);
    ctx.fillStyle = (typeof hl[i] === "string" ? hl[i] : "rgb(205, 205, 205)");
    ctx.fillRect(0, 0, metrics.bar_width, -bar_height);
    ctx.translate(metrics.bar_width + metrics.bar_gap, 0);
  }
  ctx.restore();
}

function draw_sg_x_nums(ctx, metrics, length) {
  var i;
  ctx.save();
  ctx.font = metrics.x_axis_font;
  ctx.fillStyle = "black";
  ctx.textAlign = "center";
  ctx.textBaseline = "top";
  for (i = 0; i < length; i++) {
    ctx.fillText("" + i, metrics.bar_width / 2, 0); 
    ctx.translate(metrics.bar_width + metrics.bar_gap, 0);
  }
  ctx.restore();
}

function draw_sg_y_nums(ctx, metrics) {
  var i, num, inc;
  ctx.save();
  ctx.font = metrics.y_axis_font;
  ctx.fillStyle = "black";
  ctx.textAlign = "right";
  ctx.textBaseline = "middle";
  num = metrics.y_min;
  inc = Math.ceil((metrics.y_axis_fontsize / (metrics.bar_height / (metrics.y_max - metrics.y_min))) / 5) * 5;
  for (num = metrics.y_min; num <= metrics.y_max; num += inc) {
    ctx.fillText("" + num, 0, 0);
    ctx.translate(0, -(metrics.bar_height * (inc / (metrics.y_max - metrics.y_min))));
  }

  ctx.restore();
}

function draw_sg(canvas, primaryi, secondaryi, secondaryj, spacingi) {
  "use strict";
  var secondary, spacing, i, j;
  var min_count, max_count;
  if (typeof primaryi !== "number" || typeof secondaryi !== "number" || typeof secondaryj !== "number" || typeof spacingi !== "number") {
    var showing = canvas.getAttribute("data-showing");
    if (typeof showing !== "string" || !/^\d+,\d+,\d+,\d+$/.test(showing)) return;
    var nums = canvas.getAttribute("data-showing").split(",").map(Number);
    primaryi = nums[0];
    secondaryi = nums[1];
    secondaryj = nums[2];
    spacingi = nums[3];
  } else {
    canvas.setAttribute("data-showing", "" + primaryi + "," + secondaryi + "," + secondaryj + "," + spacingi);
  }
  secondary = data.primaries[primaryi].secondaries[secondaryi][secondaryj];
  spacing = secondary.spacings[spacingi];
  // create the summed counts list
  var orients = orient_list[spacing.orient];
  var counts = [];
  for (i = 0; i < data.options.bin_pvalue_calc_range; i++) counts[i] = 0;
  for (i = 0; i < orients.length; i++) {
    for (j = 0; j < data.options.bin_pvalue_calc_range; j++) {
      counts[j] += secondary.counts[orients[i]][j];
    }
  }
  // set some default values
  var metrics = {};
  metrics.width = canvas.width;
  metrics.height = canvas.height;
  metrics.margin = 20;
  metrics.x_axis_gap = 2;
  metrics.x_axis_fontsize = 12;
  metrics.x_axis_font = "normal 12px Times, sans-serif";
  metrics.y_axis_fontsize = 12;
  metrics.y_axis_font = "normal 12px Times, sans-serif";
  metrics.graph_max_width = metrics.width - (metrics.margin * 2);
  metrics.graph_max_height = metrics.height - (metrics.margin * 2) - metrics.x_axis_gap - metrics.x_axis_fontsize;
  metrics.bar_gap = 1;
  metrics.bar_width = Math.floor((metrics.graph_max_width / data.options.bin_pvalue_calc_range) - metrics.bar_gap);
  metrics.bar_height = metrics.graph_max_height;

  // calculate some metrics
  max_count = 0;
  min_count = MAX_INT;
  for (i = 0; i < counts.length; i++) {
    if (counts[i] > max_count) max_count = counts[i];
    if (counts[i] < min_count) min_count = counts[i];
  }
  metrics.y_min = Math.floor(Math.max(min_count - 1, 0) / 5) * 5;
  metrics.y_max = Math.ceil((max_count + 1) / 5) * 5;
 
  var hl = {};
  for (i = 0; i < secondary.spacings.length; i++) {
    if (secondary.spacings[i].orient == spacing.orient) {
      hl[secondary.spacings[i].bin] = "pink";
    }
  }
  hl[secondary.spacings[spacingi].bin] = "red";
  canvas.width = canvas.width; // clear the canvas
  var ctx = canvas.getContext('2d');
  ctx.save();
  ctx.translate(metrics.margin, metrics.margin + metrics.bar_height);
  draw_sg_bars(ctx, metrics, counts, hl);
  ctx.translate(0, metrics.x_axis_gap);
  draw_sg_x_nums(ctx, metrics, counts.length);
  ctx.restore();
  ctx.save();
  ctx.translate(metrics.margin, metrics.margin + metrics.bar_height);
  draw_sg_y_nums(ctx, metrics);
  ctx.restore();
}

function make_name(motif, nbsp, should_link) {
  var name, link;
  name = motif.id + (typeof motif.alt === "string" ? (nbsp ? "\u00A0" : " ") + "(" + motif.alt + ")" : "");
  if (should_link && typeof motif.url === "string") {
    link = document.createElement("a");
    link.href = motif.url;
    link.appendChild(document.createTextNode(name));
    return link;
  } else {
    return document.createTextNode(name);
  }
}

function make_pri_table() {
  "use strict";
  var pri_table, pri_row, pri_tbody;
  var primary, secondaries, secondary, smotif;
  var row, row_mlist, mlink;
  var i, j;

  pri_table = $("pri_tbl");
  pri_row = pri_table.querySelector(".pri_row");
  pri_tbody = pri_row.parentNode;
  pri_tbody.removeChild(pri_row);
  for (i = 0; i < data.primaries.length; i++) {
    primary = data.primaries[i].motif;
    secondaries = data.primaries[i].secondaries;
    row = pri_row.cloneNode(true);
    row.querySelector(".pri_db").appendChild(document.createTextNode(data.primary_dbs[primary.db].name));
    row.querySelector(".pri_name").appendChild(make_name(primary, false, true));
    make_logo(row.querySelector(".pri_logo"), primary, false);
    row.querySelector(".pri_nlist").appendChild(document.createTextNode(secondaries.length));
    row_mlist = row.querySelector(".pri_list");
    for (j = 0; j < secondaries.length; j++) {
      if (j > 0) row_mlist.appendChild(document.createTextNode(",\u2003 "));// EM Space
      secondary = secondaries[j][0];
      smotif = data.secondary_motifs[secondary.idx];
      mlink = document.createElement("a");
      mlink.className = (i % 2 == 0 ? "ml1" : "ml2");
      mlink.appendChild(make_name(smotif, true, false));
      mlink.href = "#match_" + i + "_" + secondary.idx;
      row_mlist.appendChild(mlink);
    }
    pri_tbody.appendChild(row);
  }
}

function make_seq_table() {
  "use strict";
  var seq_table, seq_row, seq_tbody;
  var seq_db, used;
  var row;
  var i;

  seq_table = $("seq_tbl");
  seq_row = seq_table.querySelector(".seq_row");
  seq_tbody = seq_row.parentNode;
  seq_tbody.removeChild(seq_row);
  for (i = 0; i < data.sequence_dbs.length; i++) {
    seq_db = data.sequence_dbs[i];
    row = seq_row.cloneNode(true);
    row.querySelector(".seq_name").appendChild(document.createTextNode(seq_db.name));
    row.querySelector(".seq_last_modified").appendChild(document.createTextNode(seq_db.last_modified));
    row.querySelector(".seq_loaded").appendChild(document.createTextNode(seq_db.loaded));
    row.querySelector(".seq_too_short").appendChild(document.createTextNode(seq_db.excluded_too_short));
    row.querySelector(".seq_ambiguous").appendChild(document.createTextNode(seq_db.excluded_ambigs));
    row.querySelector(".seq_no_primary").appendChild(document.createTextNode(seq_db.excluded_no_match));
    row.querySelector(".seq_too_similar").appendChild(document.createTextNode(seq_db.excluded_similar));
    used = seq_db.loaded - seq_db.excluded_too_short - seq_db.excluded_ambigs - seq_db.excluded_no_match - seq_db.excluded_similar;
    row.querySelector(".seq_used").appendChild(document.createTextNode(used));

    seq_tbody.appendChild(row);
  }
}

function make_sdb_table() {
  "use strict";
  var sdb_table, sdb_row, sdb_tbody;
  var sdb_db, primary, cluster, smotif, pm_count, rm_count;
  var row;
  var i, j;

  // count how many motifs
  for (i = 0; i < data.primaries.length; i++) {
    primary = data.primaries[i];
    for (j = 0; j < primary.secondaries.length; j++) {
      cluster = primary.secondaries[j];
      data.secondary_motifs[cluster[0].idx]["hit"] = true;
    }
  }
  pm_count = [];
  rm_count = [];
  for (i = 0; i < data.sequence_dbs.length; i++) {
    pm_count[i] = 0;
    rm_count[i] = 0;
  }
  for (i = 0; i < data.secondary_motifs.length; i++) {
    smotif = data.secondary_motifs[i];
    if (smotif.hit) {
      pm_count[smotif.db]++;
    } else {
      rm_count[smotif.db]++;
    }
  }

  sdb_table = $("sdb_tbl");
  sdb_row = sdb_table.querySelector(".sdb_row");
  sdb_tbody = sdb_row.parentNode;
  sdb_tbody.removeChild(sdb_row);
  for (i = 0; i < data.secondary_dbs.length; i++) {
    sdb_db = data.secondary_dbs[i];
    row = sdb_row.cloneNode(true);
    row.querySelector(".sdb_name").appendChild(document.createTextNode(sdb_db.name));
    row.querySelector(".sdb_last_modified").appendChild(document.createTextNode(sdb_db.last_modified));
    row.querySelector(".sdb_loaded").appendChild(document.createTextNode(sdb_db.loaded - sdb_db.excluded));
    row.querySelector(".sdb_sig_motifs").appendChild(document.createTextNode(pm_count[i]));
    row.querySelector(".sdb_redundant_motifs").appendChild(document.createTextNode(rm_count[i]));
    sdb_tbody.appendChild(row);
  }
}

function update_logos(primaryi, secondaryi, secondaryj, spacingi) {
  var block, spacing;
  spacing = data.primaries[primaryi].secondaries[secondaryi][secondaryj].spacings[spacingi];
  block = document.getElementById("primary_" + primaryi);
  make_pwm_logo(block.querySelector(".sa_slogo_out"), spacing.inferred_pwm, false);

  make_pwm_logo(block.querySelector(".sa_align_up_pos"), spacing.alignment_pwm[0], false);
  make_pwm_logo(block.querySelector(".sa_align_up_neg"), spacing.alignment_pwm[1], false);
  make_pwm_logo(block.querySelector(".sa_align_dn_pos"), spacing.alignment_pwm[2], false);
  make_pwm_logo(block.querySelector(".sa_align_dn_neg"), spacing.alignment_pwm[3], false);
}

function set_sequence_list(textarea, primaryi, secondaryi, secondaryj, spacingi) {
  "use strict";
  var seqs, format, mimetype, filename;
  format = textarea.parentNode.querySelector(".sa_contr_seqs_format").value;
  if (typeof primaryi !== "number" || typeof secondaryi !== "number" || typeof secondaryj !== "number" || typeof spacingi !== "number") {
    var showing = textarea.getAttribute("data-showing");
    if (typeof showing !== "string" || !/^\d+,\d+,\d+,\d+$/.test(showing)) return;
    var nums = textarea.getAttribute("data-showing").split(",").map(Number);
    primaryi = nums[0];
    secondaryi = nums[1];
    secondaryj = nums[2];
    spacingi = nums[3];
  } else {
    textarea.setAttribute("data-showing", "" + primaryi + "," + secondaryi + "," + secondaryj + "," + spacingi);
  }

  seqs = data.primaries[primaryi].secondaries[secondaryi][secondaryj].spacings[spacingi].seqs;
  seqs = seqs.map( function (seqidx) { return data.sequence_names[seqidx]; } );
  mimetype = "text/plain";
  filename = "contributing_sequences.txt";
  if (format == 1) {
    seqs = seqs.map( function (seqid) { return seqid.replace(/^([^:]+):(\d+)-(\d+)$/, "$1\t$2\t$3"); } );
    mimetype = "text/x-bed";
    filename = "contributing_sequences.bed";
  }
  textarea.value = seqs.join("\n");
  make_download(textarea.parentNode.querySelector(".sa_contr_seqs_dl"), textarea.value, mimetype, filename);
}

function update_sequence_list(primaryi, secondaryi, secondaryj, spacingi) {
  "use strict";
  var block;
  block = document.getElementById("primary_" + primaryi);
  set_sequence_list(block.querySelector(".sa_contr_seqs"), primaryi, secondaryi, secondaryj, spacingi);
}

function update_selected_graph(primaryi, secondaryi, secondaryj, spacingi) {
  var block, graph;
  block = document.getElementById("primary_" + primaryi);
  draw_overview_graph(block.querySelector(".sa_overview_graph"), primaryi, secondaryi, secondaryj, spacingi);
  draw_sg(block.querySelector(".sa_selected_graph"), primaryi, secondaryi, secondaryj, spacingi);
}

function update_selected_spacing(primaryi, secondaryi, secondaryj, spacingi) {
  update_logos(primaryi, secondaryi, secondaryj, spacingi);
  update_sequence_list(primaryi, secondaryi, secondaryj, spacingi);
  update_selected_graph(primaryi, secondaryi, secondaryj, spacingi);
}

function make_spacing_handler(manager, row, spacingi) {
  if (manager.spacingi == spacingi) {
    manager.spacing_row = row;
    toggle_class(row, "active", true);
    update_selected_spacing(manager.primaryi, manager.secondaryi, manager.secondaryj, spacingi);
  }
  return function(e) {
    // check if already selected
    if (manager.spacingi === spacingi) return; // ignore multiple clicks
    // update selection
    if (typeof manager.spacing_row !== "undefined") toggle_class(manager.spacing_row, "active", false);
    toggle_class(row, "active", true);
    manager.spacingi = spacingi;
    manager.spacing_row = row;
    update_selected_spacing(manager.primaryi, manager.secondaryi, manager.secondaryj, spacingi);
  };
}

function update_selected_secondary(primaryi, secondaryi, secondaryj) {
  var block, graph, table, tbody, tr, td, manager, i;
  var secondary, secondary_motif, spacings, spacingi, spacing;
  var orient_names = ["up+", "up-", "dn+", "dn-", "up+/up-", "up+/dn-", "up-/dn+", "dn+/dn-", "all"];
  // create an object to track the selected row
  manager = {};
  manager.primaryi = primaryi;
  manager.secondaryi = secondaryi;
  manager.secondaryj = secondaryj;
  manager.spacingi = 0;
  // get the data
  secondary = data.primaries[primaryi].secondaries[secondaryi][secondaryj];
  secondary_motif = data.secondary_motifs[secondary.idx];
  spacings = secondary.spacings;
  // now get the elements we're manipulating
  block = document.getElementById("primary_" + primaryi);
  // fill in the secondary logo
  make_logo(block.querySelector(".sa_slogo_in"), secondary_motif, false);
  // get the spacings table
  table = block.querySelector(".sa_spacings");
  // clear the table
  for (i = table.tBodies.length - 1; i >= 0; i--) {
    table.removeChild(table.tBodies[i]);
  }
  // now add all spacings
  tbody = document.createElement("tbody");
  for (spacingi = 0; spacingi < spacings.length; spacingi++) {
    spacing = spacings[spacingi];
    tr = document.createElement("tr");
    tr.className = "sa_sp_row";
    // spacing gap
    td = document.createElement("td");
    td.className = "sa_sp_gap";
    td.appendChild(document.createTextNode(spacing.bin)); //TODO handle for bin size larger than 1
    tr.appendChild(td);
    // spacing orientation
    td = document.createElement("td");
    td.className = "sa_sp_orient";
    td.appendChild(document.createTextNode(orient_names[spacing.orient]));
    tr.appendChild(td);
    // spacing p-value
    td = document.createElement("td");
    td.className = "sa_sp_pvalue";
    td.appendChild(document.createTextNode(spacing.pvalue.toExponential(2)));
    tr.appendChild(td);
    // check for clicks
    tr.addEventListener("click", make_spacing_handler(manager, tr, spacingi), false);
    tbody.appendChild(tr);
  }
  table.appendChild(tbody);
  
}

function make_secondary_handler(manager, row, secondaryi, secondaryj) {
  if (manager.secondaryi === secondaryi && manager.secondaryj === secondaryj) {
    manager.secondary_row = row;
    toggle_class(row, "active", true);
    update_selected_secondary(manager.primaryi, secondaryi, secondaryj);
  }
  return function(e) {
    // check if already selected
    if (manager.secondaryi === secondaryi && manager.secondaryj === secondaryj) return; // ignore multiple clicks
    // update selection
    if (typeof manager.secondary_row !== "undefined") toggle_class(manager.secondary_row, "active", false);
    toggle_class(row, "active", true);
    manager.secondaryi = secondaryi;
    manager.secondaryj = secondaryj;
    manager.secondary_row = row;
    update_selected_secondary(manager.primaryi, secondaryi, secondaryj);
  };
}

function update_secondaries_list(primaryi) {
  var block, table, tbody, tr, td, i, manager;
  var secondaries, secondary, secondary_motif, secondaryi, secondaryj, best_sp;
  var nmotifs, evalue, gap;
  var orient_desc = ["upstream / same strand", "upstream / opposite strand", 
      "downstream / same strand", "downstream / opposite strand", 
      "upstream / secondary palindromic", "upstream / primary palindromic", 
      "downstream / primary palindromic", "downstream / secondary palindromic", 
      "all / both palindromic"];
  // count total motifs so we can do E-value conversions
  nmotifs = 0;
  for (i = 0; i < data.secondary_dbs.length; i++) {
    nmotifs += (data.secondary_dbs[i].loaded - data.secondary_dbs[i].excluded);
  }
  // create an object to track the selected row
  manager = {};
  manager.primaryi = primaryi;
  manager.secondaryi = 0;
  manager.secondaryj = 0;

  // now get the elements we're manipulating
  block = document.getElementById("primary_" + primaryi);
  table = block.querySelector(".sa_table");
  // clear the table
  for (i = table.tBodies.length - 1; i >= 0; i--) {
    table.removeChild(table.tBodies[i]);
  }
  // now add all secondaries (maybe we will filter and sort?)
  secondaries = data.primaries[primaryi].secondaries;
  tbody = document.createElement("tbody");
  for (secondaryi = 0; secondaryi < secondaries.length; secondaryi++) {
    var cluster_name = data.secondary_motifs[secondaries[secondaryi][0].idx].id;
    for (secondaryj = 0; secondaryj < secondaries[secondaryi].length; secondaryj++) {
      secondary = secondaries[secondaryi][secondaryj];
      secondary_motif = data.secondary_motifs[secondary.idx];
      best_sp = secondary.spacings[0];
      tr = document.createElement("tr");
      tr.className = "sa_row";
      add_text_cell(tr, secondary_motif.id, "sa_id"); // secondary motif id
      add_text_cell(tr, secondary_motif.alt, "sa_id"); // secondary motif alt
      add_text_cell(tr, cluster_name, "sa_cluster"); // cluster
      evalue = (best_sp.pvalue * nmotifs);
      add_text_cell(tr, evalue.toExponential(2), "sa_evalue");// secondary best spacing E-value
      gap = (best_sp.bin * data.options.bin_size);
      if (data.options.bin_size > 1) gap = "" + gap + "-" + (gap + data.options.bin_size - 1);
      add_text_cell(tr, gap, "sa_gap");
      add_text_cell(tr, orient_desc[best_sp.orient]);
      add_cell(tr, make_minimal_spacing_diagram(secondary.spacings), "sa_spacings"); // spacing diagram
      // check for clicks
      tr.addEventListener("click", make_secondary_handler(manager, tr, secondaryi, secondaryj), false);
      tbody.appendChild(tr);
    }
  }
  table.appendChild(tbody);
}

function make_contr_seqs_format_handler(textarea) {
  return function(e) {
    set_sequence_list(textarea);
  };
}

function make_spacing_analysis() {
  "use strict";
  var template, container, block, checkbox, label;
  var primaryi, primary_motif, orient;
  // get the template and hide it
  template = document.getElementById("tmpl_primary");
  // get the container
  container = template.parentNode;
  // empty the container of everything but the primary template
  // note that the primary template is hidden by css based on its ID
  container.removeChild(template);
  container.innerHTML = "";
  container.appendChild(template);
  // loop over primary motifs
  for (primaryi = 0; primaryi < data.primaries.length; primaryi++) {
    primary_motif = data.primaries[primaryi].motif;
    // make a copy of the template
    block = template.cloneNode(true);
    // set the id
    block.id = "primary_" + primaryi;
    // set the name
    block.querySelector(".sa_primary_name").appendChild(make_name(primary_motif));
    // make the logo
    make_logo(block.querySelector(".sa_plogo_in"), primary_motif, false);
    // add event listener to format selector
    block.querySelector(".sa_contr_seqs_format").addEventListener("click", make_contr_seqs_format_handler(block.querySelector(".sa_contr_seqs")), false);
    container.appendChild(block);
    // populate the list of secondaries
    update_secondaries_list(primaryi);
  }
}

function make_program_summary() {
  "use strict";
  $("version").appendChild(document.createTextNode(data.version));
  $("release").appendChild(document.createTextNode(data.release));
  $("cmd").value = data.cmd.join(" ");
  $("runtime").appendChild(document.createTextNode(data.run_time.real));
}

/*
 * hover_logo
 *
 * Activated when the user hovers their cursor over a row in the centrally 
 * enriched motifs table. After a fifth of a second delay, displays a box with 
 * the logo and reverse complement logo.
 */
var logo_row = null;
var logo_timer = null;
function hover_logo(e) {
  var popup;
  if (this === logo_row) return;
  logo_row = this;
  if (logo_timer) clearTimeout(logo_timer);
  logo_row.addEventListener('mousemove', move_logo, false);
  popup = $("logo_popup");
  if (popup["data_motif"] != logo_row["data_motif"]) {
    logo_timer = setTimeout(popup_logo, 200);
  } else {
    popup.style.display = "block";
  }
}

/*
 * dehover_logo
 *
 * Activated when the user moves their cursor off a row in the centrally 
 * enriched motifs table. Hides the logo box (or stops it from being displayed).
 */
function dehover_logo(e) {
  var popup = $("logo_popup");
  popup.style.display = "none";
  if (logo_timer) clearTimeout(logo_timer);
  if (logo_row) logo_row.removeEventListener('mousemove', move_logo, false);
  logo_row = null;
  logo_timer = null;
}

/*
 * move_logo
 * 
 * keeps the motif logo at a set distance from the cursor.
 */
function move_logo(e) {
  var popup = $("logo_popup");
  popup.style.left = (e.pageX + 20) + "px";
  popup.style.top = (e.pageY + 20) + "px";
}
