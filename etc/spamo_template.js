var alphabet = new Alphabet(data.alphabet, data.background);

var DelayLogoTask = function(logo, canvas) {
  "use strict";
  this.logo = logo;
  this.canvas = canvas;
};

DelayLogoTask.prototype.run = function () {
  "use strict";
  draw_logo_on_canvas(this.logo, this.canvas);
};

function make_logo(canvas, motif, rc) {
  var pspm;
  pspm = new Pspm(motif.pwm, motif.id, motif.ltrim, motif.rtrim, motif.nsites);
  if (rc) pspm.reverse_complement(alphabet);
  var logo = new Logo(alphabet, "");
  logo.add_pspm(pspm, 0);
  canvas.width = canvas.width; // clear canvas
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

function draw_spacing_graph2(ctx, width, height, min_count, max_count, counts, base_colour, highlights) {
  var i, gap, point_width, point_height, point_left, point_top;
  gap = 1;
  point_width = 2;
  point_left = -(point_width / 2);
  for (i = 0; i < counts.length; i++) {
    point_top = Math.round((height - ((counts[i] - min_count) / (max_count - min_count)) * height) - (point_width / 2));
    if (highlights[i]) {
      ctx.fillStyle = highlights[i];
    } else {
      ctx.fillStyle = base_colour;
    }
    ctx.fillRect(point_left, point_top, point_width, point_width);
    point_left += point_width + gap;
  }
}

function draw_overview_graph(canvas, primaryi, secondaryi, secondaryj) {
  "use strict";
  function add_counts(target, source) {
    var i;
    for (i = target.length; i < source.length; i++) target[i] = 0;
    for (i = 0; i < source.length; i++) target[i] += source[i];
  }
  var secondary, ctx, counts, count, highlights, min_count, max_count, i, j, orient;
  if (typeof primaryi !== "number" || typeof secondaryi !== "number" || typeof secondaryj !== "number") {
    var showing = canvas.getAttribute("data-showing");
    if (typeof showing !== "string" || !/^\d+,\d+,\d+$/.test(showing)) return;
    var nums = canvas.getAttribute("data-showing").split(",").map(Number);
    primaryi = nums[0];
    secondaryi = nums[1];
    secondaryj = nums[2];
  } else {
    canvas.setAttribute("data-showing", "" + primaryi + "," + secondaryi + "," + secondaryj);
  }
  secondary = data.primaries[primaryi].secondaries[secondaryi][secondaryj];
  // get a maximum count
  max_count = 0;
  min_count = 9007199254740992; // Max int
  for (i = 0; i < secondary.counts[0].length; i++) {
    for (j = 0; j < 4; j++) {
      count = secondary.counts[j][i];
      if (count > max_count) max_count = count;
      if (count < min_count) min_count = count;
    }
  }
  //max_count *= 4;
  // clear the canvas
  canvas.width = secondary.counts[0].length * 3 + 10;
  // draw
  ctx = canvas.getContext('2d');
  ctx.translate(5, 5);
  for (orient = 0; orient <= 8; orient++) {
    if (!canvas.parentNode.querySelector("input.oview_orient_" + orient).checked) continue;
    // prepare the counts
    counts = [];
    if (orient == 0 || orient == 4 || orient == 5 || orient == 8) add_counts(counts, secondary.counts[0]);
    if (orient == 1 || orient == 4 || orient == 6 || orient == 8) add_counts(counts, secondary.counts[1]);
    if (orient == 2 || orient == 6 || orient == 7 || orient == 8) add_counts(counts, secondary.counts[2]);
    if (orient == 3 || orient == 5 || orient == 7 || orient == 8) add_counts(counts, secondary.counts[3]);
    // scale the counts
    if (orient == 8) {
      for (i = 0; i < counts.length; i++) {
        counts[i] /= 4;
      }
    } else if (orient >= 4) {
      for (i = 0; i < counts.length; i++) {
        counts[i] /= 2;
      }
    }
    var base_colour, highlight_colour;
    base_colour = "#000";
    highlight_colour = "#F00";

    // create a list of highlights
    highlights = {};
    for (i = 0; i < secondary.spacings.length; i++) {
      if (secondary.spacings[i].orient == orient) {
        highlights[secondary.spacings[i].bin] = highlight_colour;
      }
    }
    draw_spacing_graph2(ctx, canvas.width - 10, canvas.height - 10, min_count, max_count, counts, base_colour, highlights);
  }
}


function draw_selected_graph(canvas, primaryi, secondaryi, secondaryj, spacingi) {
  "use strict";
  function add_counts(target, source) {
    var i;
    for (i = target.length; i < source.length; i++) target[i] = 0;
    for (i = 0; i < source.length; i++) target[i] += source[i];
  }
  var secondary, spacing, i, j;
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
  // get a maximum count
  var max_count = 0;
  var min_count = 9007199254740992; // Max int
  for (i = 0; i < secondary.counts[0].length; i++) {
    for (j = 0; j < 4; j++) {
      var count = secondary.counts[j][i];
      if (count > max_count) max_count = count;
      if (count < min_count) min_count = count;
    }
  }
  max_count *= 4;
  var orient = spacing.orient;
  var counts = [];
  if (orient == 0 || orient == 4 || orient == 5 || orient == 8) add_counts(counts, secondary.counts[0]);
  if (orient == 1 || orient == 4 || orient == 6 || orient == 8) add_counts(counts, secondary.counts[1]);
  if (orient == 2 || orient == 6 || orient == 7 || orient == 8) add_counts(counts, secondary.counts[2]);
  if (orient == 3 || orient == 5 || orient == 7 || orient == 8) add_counts(counts, secondary.counts[3]);

  var width = canvas.width;
  var height = canvas.height;
  var gap, bar_width, bar_height, bar_left, bar_top;
  gap = 1;
  bar_width = Math.floor((width / data.options.bin_pvalue_calc_range) - gap);
  bar_left = 0;
  canvas.width = canvas.width;
  var ctx = canvas.getContext('2d');
  for (i = 0; i < data.options.bin_pvalue_calc_range; i++) {
    bar_height = Math.round(((counts[i] - min_count) / (max_count - min_count)) * height)
    bar_top = height - bar_height;
    ctx.fillStyle = "black";
    if (i == spacing.bin) ctx.fillStyle = "red";
    ctx.fillRect(bar_left, bar_top, bar_width, bar_height);
    bar_left += bar_width + gap;
  }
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

function update_sequence_list(primaryi, secondaryi, secondaryj, spacingi) {
  "use strict";
  var block, textarea, seqs;
  block = document.getElementById("primary_" + primaryi);
  textarea = block.querySelector(".sa_contr_seqs");
  seqs = data.primaries[primaryi].secondaries[secondaryi][secondaryj].spacings[spacingi].seqs;
  textarea.value = seqs.map( function (seqidx) { return data.sequence_names[seqidx]; } ).join("\n");
}

function update_selected_graph(primaryi, secondaryi, secondaryj, spacingi) {
  var block, graph;
  block = document.getElementById("primary_" + primaryi);
  draw_selected_graph(block.querySelector(".sa_selected_graph"), primaryi, secondaryi, secondaryj, spacingi);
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
  var block, graph, table, tbody, tr, td, manager;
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
  // fill in the overview graph
  draw_overview_graph(block.querySelector(".sa_overview_graph"), primaryi, secondaryi, secondaryj);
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
  var block, table, tbody, tr, td, i, nmotifs, evalue, manager;
  var secondaries, secondary, secondary_motif, secondaryi, secondaryj;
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
  for (secondaryi = 0; secondaryi < secondaries.length; secondaryi++) {
    tbody = document.createElement("tbody");
    for (secondaryj = 0; secondaryj < secondaries[secondaryi].length; secondaryj++) {
      secondary = secondaries[secondaryi][secondaryj];
      secondary_motif = data.secondary_motifs[secondary.idx];
      tr = document.createElement("tr");
      tr.className = "sa_row";
      // secondary motif name
      td = document.createElement("td");
      td.className = "sa_name";
      td.appendChild(make_name(secondary_motif));
      tr.appendChild(td);
      // secondary best spacing E-value
      evalue = (secondary.spacings[0].pvalue * nmotifs);
      td = document.createElement("td");
      td.className = "sa_evalue";
      td.appendChild(document.createTextNode(evalue.toExponential(2)));
      tr.appendChild(td);
      // spacing diagram
      td = document.createElement("td");
      td.className = "sa_spacings";
      td.appendChild(make_minimal_spacing_diagram(secondary.spacings));
      tr.appendChild(td);
      // check for clicks
      tr.addEventListener("click", make_secondary_handler(manager, tr, secondaryi, secondaryj), false);
      tbody.appendChild(tr);
    }
    table.appendChild(tbody);
  }
}

function make_orient_handler(canvas) {
  return function(e) {
    draw_overview_graph(canvas);
  }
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
    // set ids for the checkboxes
    for (orient = 0; orient <= 8; orient++) {
      checkbox = block.querySelector("input.oview_orient_" + orient);
      label = block.querySelector("label.oview_orient_" + orient);
      checkbox.id = "oview_" + primaryi + "_" + orient;
      label.htmlFor = checkbox.id;
      checkbox.addEventListener("click", make_orient_handler(block.querySelector(".sa_overview_graph")), false);
    }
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
