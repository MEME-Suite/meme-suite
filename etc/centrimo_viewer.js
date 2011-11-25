var colours = ["white", "cyan", "blue", "#FF00FF", "#00FF00", "red"];
var INT_MAX = 9007199254740992;

var selected = [null, null, null, null, null];
var selected_swatches = [null, null, null, null, null];
var updating_swatch = null;
var swatch_ind = [];
set_initial_selected();

function set_initial_selected() {
  var motifs = data["motifs"];
  for (var i = 0; i < 5; i++) {
    var motif = motifs[i];
    motif["colouri"] = i+1;
    selected[i] = motif;
  }
}

function $(el) {
  return document.getElementById(el);
}

// gets the x and y offset of an element
// from http://www.quirksmode.org/js/findpos.html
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


function page_loaded() {
  try_setup();
}

function page_shown(evt) {
  if (evt.persisted) try_setup();
}

function toggle_filter(chkbox, filter_id) {
  $(filter_id).disabled = !(chkbox.checked);
}

function try_setup() {
  $("filter_id").disabled = !($("filter_on_id").checked);
  $("filter_alt").disabled = !($("filter_on_alt").checked);
  $("filter_evalue").disabled = !($("filter_on_evalue").checked);
  $("filter_binwidth").disabled = !($("filter_on_binwidth").checked);
  $("filter_binratio").disabled = !($("filter_on_binratio").checked);

  try_tabulate();
  try_graph();
}

function try_tabulate() {
  var evalue_re = /^([+]?\d+(?:\.\d+)?)(?:[eE]([+-]\d+))?$/;
  //make a list of the filtered data
  // get the id filter
  var filter_on_id = $("filter_on_id").checked;
  var id_pat = $("filter_id").value;
  var id_re;
  try {
    if (filter_on_id) id_re = new RegExp(id_pat);
  } catch (err) {
    filter_on_id = false;
  }
  // get the name filter
  var filter_on_alt = $("filter_on_alt").checked;
  var alt_pat = $("filter_alt").value;
  var alt_re;
  try {
    if (filter_on_alt) alt_re = new RegExp(alt_pat);
  } catch (err) {
    filter_on_alt = false;
  }
  // get the evalue filter
  var filter_on_evalue = $("filter_on_evalue").checked;
  var evalue_text = $("filter_evalue").value;
  var log_pvalue_max;
  if (filter_on_evalue) {
    var parts = evalue_re.exec(evalue_text);
    if (parts) {
      var m = parseFloat(parts[1]);
      var e = (parts.length == 3 && parts[2] != null ? parseInt(parts[2]) : 0);
      var log_evalue = (((Math.log(m)/Math.log(10)) + e) * Math.log(10));
      log_pvalue_max = log_evalue - Math.log(data['tested']);
    } else {
      filter_on_evalue = false;
    }
  }
  // get the bin width filter
  var filter_on_binwidth = $("filter_on_binwidth").checked;
  var binwidth_max = parseInt($("filter_binwidth").value);
  if (binwidth_max < 1) {
    filter_on_binwidth = false;
  }
  // get the bin ratio filter
  var filter_on_binratio = $("filter_on_binratio").checked;
  var binratio_max = parseFloat($("filter_binratio").value);
  if (binratio_max < 0 || binratio_max > 1) {
    filter_on_binratio = false;
  }
  // iterate over all the motifs and discard those which don't match the filter
  var motifs = data['motifs'];
  var filtered = [];
  for (var i = 0; i < motifs.length; i++) {
    var motif = motifs[i];
    if (filter_on_id && !id_re.test(motif['id'])) continue;
    if (filter_on_alt && !alt_re.test(motif['alt'])) continue;
    if (filter_on_evalue && motif['log_adj_pvalue'] > log_pvalue_max) continue;
    if (filter_on_binwidth && motif['bin_width'] > binwidth_max) continue;
    if (filter_on_binratio && motif['bin_ratio'] > binratio_max) continue;
    filtered.push(motif);
  }
  // sort by evalue (for now)
  var sort_cmp;
  switch(parseInt($('sort').value)) {
    case 0:
      sort_cmp = sort_id;
      break;
    case 1:
      sort_cmp = sort_alt;
      break;
    case 2:
      sort_cmp = sort_evalue;
      break;
    case 3:
      sort_cmp = sort_binwidth;
      break;
    case 4:
      sort_cmp = sort_binratio;
      break;
    default:
      sort_cmp = sort_evalue;
  }
  filtered.sort(sort_cmp);
  // limit the list
  var limit = parseInt($("show_count").value);
  if (isNaN(limit)) limit = 10;
  else if (limit < 1) limit = 1;
  if (filtered.length > limit) filtered.length = limit;
  // re-add any omitted selected motifs
  outer_loop:
  for (var i = 0; i < selected.length; i++) {
    if (selected[i] == null) continue;
    for (var j =0; j < filtered.length; j++) {
      if (filtered[j]['id'] === selected[i]['id']) {
        continue outer_loop;
      }
    }
    filtered.push(selected[i]);
  }
  filtered.sort(sort_cmp);

  // clear the table and add the items
  var tbl = $("motifs");
  var tbody = tbl.tBodies[0];
  while (tbody.rows.length > 0) {
    tbody.deleteRow(0);
  }
  // add the new rows to the table
  for (var i = 0; i < filtered.length; i++) {
    var motif = filtered[i];
    var row = tbody.insertRow(tbody.rows.length);
    add_swatch_cell(row, motif);
    add_text_cell(row, motif['id']);
    add_text_cell(row, motif['alt']);
    add_text_cell(row, motif['adj_evalue']);
    add_text_cell(row, motif['bin_width'], 'bin_width');
    add_text_cell(row, motif['bin_prob']);
  }
}

function add_text_cell(row, text, cls) {
  var cell = row.insertCell(row.cells.length);
  if (text) cell.appendChild(document.createTextNode(text));
  if (cls) cell.className = cls;
}

function add_swatch_cell(row, motif) {
  var cell = row.insertCell(row.cells.length);
  var swatch = document.createElement('div');
  swatch.className = 'swatch';
  // attach the motif as a property of the swatch
  swatch['motif'] = motif;
  var colouri = motif['colouri'];
  if (colouri) {
    swatch.style.backgroundColor = colours[colouri];
    if (colouri != 0) selected_swatches[colouri-1] = swatch;
  }
  swatch.onclick = click_swatch;
  cell.appendChild(swatch);
}

function click_swatch(e) {
  var swatch;
  if (!e) var e = window.event;
  if (e.target) swatch = e.target;
  else if (e.srcElement) swatch = e.srcElement;
  if (swatch.nodeType == 3) swatch = swatch.parentNode;
  var motif = swatch['motif'];
  var xy = coords(swatch);
  var swatch_chooser = $("swatch_chooser");
  swatch_chooser.style.left = xy[0] + "px";
  swatch_chooser.style.top = xy[1] + "px";
  var colouri = (motif['colouri'] ? motif['colouri'] : 0);
  $("swatch0").style.backgroundColor = colours[colouri];
  swatch_ind[0] = colouri;
  for (var i = 0, j = 1; i < colours.length; i++) {
    if (i == colouri) continue;
    var colourpatch = $("swatch"+j);
    colourpatch.style.backgroundColor = colours[i];
    swatch_ind[j] = i;
    j++;
  }
  updating_swatch = swatch;
  $("swatch_chooser").style.display = "block";
}

function choose_swatch(index) {
  if (updating_swatch == null) return;
  var motif = updating_swatch['motif'];
  var prev_colouri = motif['colouri'];
  var new_colouri = swatch_ind[index];
  if (prev_colouri != new_colouri) {
    if (prev_colouri != 0) {
      selected[prev_colouri-1] = null;
    }
    if (new_colouri == 0) {
      delete motif['colouri'];
    } else {
      var overwriting = selected[new_colouri-1];
      if (overwriting != null) {
        delete overwriting['colouri'];
        selected_swatches[new_colouri-1].style.backgroundColor = colours[0];
      }
      motif['colouri'] = new_colouri;
      selected[new_colouri-1] = motif;
    }
    selected_swatches[new_colouri-1] = updating_swatch;
    updating_swatch.style.backgroundColor = colours[new_colouri];
    try_graph();
  }
  $("swatch_chooser").style.display = "none";
}

function sort_id(m1, m2) {
  return m1['id'].localeCompare(m2['id']);
}

function sort_alt(m1, m2) {
  var diff;
  if (m1['alt'] && m2['alt']) {
    diff = m1['alt'].localeCompare(m2['alt']);
  } else {
    if (m1['alt']) {
      return -1;
    } else {
      return 1;
    }
  }
  if (diff != 0) return diff;
  diff = m1['log_adj_pvalue'] - m2['log_adj_pvalue'];
  if (diff != 0) return diff;
  diff = m1['bin_width'] - m2['bin_width'];
  if (diff != 0) return diff;
  return m1['id'].localeCompare(m2['id']);
}

function sort_evalue(m1, m2) {
  var diff;
  diff = m1['log_adj_pvalue'] - m2['log_adj_pvalue'];
  if (diff != 0) return diff;
  diff = m1['bin_width'] - m2['bin_width'];
  if (diff != 0) return diff;
  return m1['id'].localeCompare(m2['id']);
}

function sort_binwidth(m1, m2) {
  var diff;
  diff = m1['bin_width'] - m2['bin_width'];
  if (diff != 0) return diff;
  diff = m1['log_adj_pvalue'] - m2['log_adj_pvalue'];
  if (diff != 0) return diff;
  return m1['id'].localeCompare(m2['id']);
}

function sort_binratio(m1, m2) {
  var diff;
  diff = m1['bin_prob'] - m2['bin_prob'];
  if (diff != 0) return diff;
  diff = m1['log_adj_pvalue'] - m2['log_adj_pvalue'];
  if (diff != 0) return diff;
  diff = m1['bin_width'] - m2['bin_width'];
  if (diff != 0) return diff;
  return m1['id'].localeCompare(m2['id']);
}

function try_graph() {
  var canvas = $("graph");
  canvas.width = canvas.width;
  var motif_list = $("motif_list");
  var windo = parseInt($("windo").value);
  var type = parseInt($("plot_type").value);
  if (canvas.getContext) {
    var ctx = canvas.getContext('2d');
    var motifs = [];
    for (var i = 0; i < selected.length; i++) 
      if (selected[i] != null) motifs.push(selected[i]);
    var graph = calc_graph(type, windo, data['seqlen'], motifs);
    draw_graph(ctx, canvas.width, canvas.height, graph);
  }
}

function calc_graph(type, windo, seq_len, motifs) {
  if (motifs.length == 0) {
    return {'lines': [], 'scale': calc_Y_scale(1.0), 'start': -(seq_len / 2), 
      'length': seq_len}; 
  }
  var graph = {};
  // find sequence mid point
  var mid = seq_len / 2;
  // find minimum and maximum x values
  var trim = 0;
  for (var i = 0; i < motifs.length; i++) {
    var motif = motifs[i];
    if (motif['len'] > trim) trim = motif['len'];
  }
  var start = trim + 1;
  var end = seq_len - trim;
  var lines;
  switch (type) {
    case 0:
      lines = calc_windowed_avg(motifs, mid, start, end, windo);
      break;
    case 1:
      lines = calc_moving_avg(motifs, mid, start, end, windo);
      break;
    case 2:
      lines = calc_moving_avg2(motifs, mid, start, end, windo);
      break;
    default:
      throw "Unknown graph type (" + type + ")";
  }
  var max_prob = 0;
  for (var i = 0; i < lines.length; i++) {
    if (max_prob < lines[i]['max']) max_prob = lines[i]['max'];
  }
  graph['lines'] = lines;
  graph['scale'] = calc_Y_scale(max_prob);
  graph['start'] = -mid;
  graph['length'] = seq_len;
  return graph;
}

function calc_moving_avg(motifs, mid, start, end, windo) {
  var lines = [];
  // calculate the x positions translating so the center is zero
  var x = [];
  for (var i = start; i < end - (windo - 1); i++) {
    var val = i + (windo/2) - mid;
    x.push(val);
  }
  for (var i = 0; i < motifs.length; i++) {
    var max_prob = 0;
    var motif = motifs[i];
    var sites = motif['sites'];
    var start_i = start - (motif['len'] + 1);
    var end_i = start_i + (end - start) - (windo - 1);
    var y = [];
    for (var j = start_i; j < end_i; j++) {
      var sum = 0;
      for (var k = 0; k < windo; k++) {
        sum += sites[j + k];
      }
      var avg = sum / windo;
      var prob = avg / motif['total_sites'];
      if (prob > max_prob) max_prob = prob;
      y.push(prob);
    }
    lines.push({'x': x, 'y': y, 'max': max_prob, 
      'colour': colours[motif['colouri']]});
  }
  return lines;
}

function calc_moving_avg2(motifs, mid, start, end, windo) {
  var lines = [];
  var half_window = windo / 2;
  var weights = [];
  var total_weight = 0;
  for (var i = 0; i < windo; i++) {
    var pos = i + 0.5;
    var weight = (pos < half_window ? pos / half_window : (windo - pos) / half_window);
    weights.push(weight);
    total_weight += weight;
  }
  // calculate the x positions translating so the center is zero
  var x = [];
  for (var i = start; i < end - (windo - 1); i++) {
    var val = i + (windo/2) - mid;
    x.push(val);
  }
  for (var i = 0; i < motifs.length; i++) {
    var max_prob = 0;
    var motif = motifs[i];
    var sites = motif['sites'];
    var start_i = start - (motif['len'] + 1);
    var end_i = start_i + (end - start) - (windo - 1);
    var y = [];
    for (var j = start_i; j < end_i; j++) {
      var sum = 0;
      for (var k = 0; k < windo; k++) {
        sum += sites[j + k] * weights[k];
      }
      var avg = sum / total_weight;
      var prob = avg / motif['total_sites'];
      if (prob > max_prob) max_prob = prob;
      y.push(prob);
    }
    lines.push({'x': x, 'y': y, 'max': max_prob, 
      'colour': colours[motif['colouri']]});
  }
  return lines;
}

function calc_windowed_avg(motifs, mid, start, end, windo) {
  var lines = [];
  // calculate the start and end windows which result in a window centered on 0
  var center_window = mid - Math.round(windo/2);
  var windows_on_left = Math.floor((center_window - start) / windo);
  var windows_on_right = Math.floor((end - center_window) / windo);
  // shrink to bounds of complete windows
  var window_start = center_window - (windows_on_left * windo);
  var window_end = center_window + windows_on_right * windo;
  // calculate the x positions translating so the center is zero
  var x = [];
  for (var i = window_start; i < window_end; i += windo) {
    var val = i + (windo/2) - mid;
    x.push(val);
  }
  // process each window and calculate probabilities
  for (var i = 0; i < motifs.length; i++) {
    var max_prob = 0;
    var motif = motifs[i];
    var sites = motif['sites'];
    var start_i = window_start - (motif['len'] + 1);
    var end_i = start_i + (window_end - window_start);
    var y = [];
    for (var j = start_i; j < end_i; j += windo) {
      var sum = 0;
      for (var k = 0; k < windo; k++) {
        sum += sites[j + k];
      }
      var avg = sum / windo;
      var prob = avg / motif['total_sites'];
      if (prob > max_prob) max_prob = prob;
      y.push(prob);
    }
    lines.push({'x': x, 'y': y, 'max': max_prob, 
      'colour': colours[motif['colouri']]});
  }
  return lines;
}

function calc_Y_scale(max_prob) {
  if (max_prob == 0) return {'max': 0.01, 'inc': 0.002, 'digits':3};
  // find the minimum number of decimals needed to display the largest
  // digit of the maximum probability
  var decimals = Math.ceil(-(Math.log(max_prob) / Math.log(10)));
  // calculate an increment which is (at minimum) 10 times smaller the the max
  var inc = Math.pow(10, -(decimals+1));
  // round-up the maximum probabilty to its largest digit
  var rounder = Math.pow(10, decimals);
  var max = Math.ceil(max_prob * rounder) / rounder;
  // adjust the increment so it's between 5 and 12 times the maximum
  // probability
  if (inc * 5 < max && inc * 12 > max) {
    inc *= 1;
  } else if (inc * 10 < max && inc * 24 > max) {
    inc *= 2;
  } else if (inc * 25 < max && inc * 60 > max) {
    inc *= 5;
  } else if (inc * 50 < max && inc * 120 > max) {
    inc *= 10;
  }
  while (max - inc >= max_prob) max -= inc;
  return {'max': max, 'inc': inc, 'digits': decimals+1};
  
}

function draw_graph(ctx, w, h, graph) {
  var gap = 10;
  var l_margin = gap + 30 + 10 * (2 + graph['scale']['digits']);
  var t_margin = 20;
  var b_margin = 60;
  var r_margin = 10;

  ctx.save();
  ctx.beginPath();
  ctx.moveTo(l_margin - 0.5, t_margin +0.5);
  ctx.lineTo(l_margin - 0.5, h - (b_margin - 0.5));
  ctx.lineTo(w - r_margin - 0.5, h - (b_margin - 0.5));
  ctx.lineTo(w - r_margin - 0.5, t_margin +0.5);
  ctx.lineTo(l_margin - 0.5, t_margin +0.5);
  ctx.stroke();
  ctx.save();
  ctx.translate(l_margin, t_margin);
  draw_y_axis(ctx, 0, h - (t_margin + b_margin), graph);
  ctx.restore();
  ctx.save();
  ctx.translate(gap, t_margin);
  draw_y_axis_label(ctx, l_margin, h - (t_margin + b_margin));
  ctx.restore();
  ctx.save();
  ctx.translate(l_margin, h - b_margin);
  draw_x_axis(ctx, w - (l_margin + r_margin), b_margin, graph);
  ctx.restore();
  ctx.translate(l_margin, t_margin);
  draw_top_axis(ctx, w - (l_margin + r_margin), 0, graph);
  ctx.restore();
  ctx.save();
  ctx.translate(l_margin, h - b_margin);
  draw_x_axis_label(ctx, w - (l_margin + r_margin), b_margin - gap);
  ctx.restore();
  ctx.save();
  ctx.translate(l_margin, t_margin);
  draw_lines(ctx, w - (l_margin + r_margin), h - (t_margin + b_margin), graph);
  ctx.restore();
  ctx.restore();
}

function draw_x_axis(ctx, w, h, graph) {
  ctx.save();
  ctx.translate(w / 2, 0);
  var tick_max = graph['length'] / 2;
  var scale_x = w / graph['length'];
  ctx.beginPath();
  ctx.moveTo(0.5, -5);
  ctx.lineTo(0.5, 3);
  ctx.stroke();
  ctx.font = "14pt Arial";
  ctx.textBaseline = "top";
  ctx.textAlign = "center";
  ctx.fillText("0", 0, 5);
  for (var i = 50; i < tick_max; i += 50) {
    var x = Math.round(i * scale_x) + 0.5;
    ctx.beginPath();
    ctx.moveTo(x, -5);
    ctx.lineTo(x, 3);
    ctx.stroke();
    ctx.fillText(""+i, x, 5);
    ctx.beginPath();
    ctx.moveTo(-x, -5);
    ctx.lineTo(-x, 3);
    ctx.stroke();
    ctx.fillText(""+(-i), -x, 5);
  }
  ctx.restore();
}

function draw_top_axis(ctx, w, h, graph) {
  ctx.save();
  ctx.translate(w / 2, 0);
  var tick_max = graph['length'] / 2;
  var scale_x = w / graph['length'];
  ctx.beginPath();
  ctx.moveTo(0.5, 0);
  ctx.lineTo(0.5, 8);
  ctx.stroke();
  for (var i = 50; i < tick_max; i += 50) {
    var x = Math.round(i * scale_x) + 0.5;
    ctx.beginPath();
    ctx.moveTo(x, 0);
    ctx.lineTo(x, 8);
    ctx.stroke();
    ctx.beginPath();
    ctx.moveTo(-x, 0);
    ctx.lineTo(-x, 8);
    ctx.stroke();
  }
  ctx.restore();
}

function draw_x_axis_label(ctx, w, h) {
  ctx.save();
  ctx.font = "14pt Arial";
  ctx.textAlign = "center";
  ctx.textBaseline = "bottom";
  ctx.fillText("Position of Best Site in Sequence", w/2, h);
  ctx.restore();
}

function draw_y_axis(ctx, w, h, graph) {
  var scale = graph['scale'];
  ctx.save();
  ctx.font = "14pt Arial";
  ctx.textBaseline = "middle";
  ctx.textAlign = "right";

  var y_scale = h / scale['max'];
  for (var p = 0; p < scale['max']; p += scale['inc']) {
    var y = Math.round(h - p * y_scale) + 0.5;
    draw_y_tic(ctx, scale['digits'], y, p);
  }
  draw_y_tic(ctx, scale['digits'], 0.5, scale['max']);

  ctx.restore();
}

function draw_y_tic(ctx, digits, y, p) {
  ctx.beginPath();
  ctx.moveTo(5, y);
  ctx.lineTo(-3, y);
  ctx.stroke();
  ctx.fillText(p.toFixed(digits), -5, y);
}

function draw_y_axis_label(ctx, w, h) {
  ctx.save();
  ctx.translate(0, h/2);
  ctx.rotate(-Math.PI / 2);
  ctx.font = "14pt Arial";
  ctx.textBaseline = "top";
  ctx.textAlign = "center";
  ctx.fillText("Probability", 0, 0);
  ctx.restore();
}

function draw_lines(ctx, w, h, graph) {
  ctx.save();
  ctx.translate(w/2, 0);
  ctx.strokeStyle = '#DDD';
  ctx.beginPath();
  ctx.moveTo(0.5, 8);
  ctx.lineTo(0.5, h-8);
  ctx.stroke();
  ctx.restore();
  if (graph == null) return;
  ctx.save();
  ctx.lineWidth = 3;
  var lines = graph['lines'];
  var scale_y = h / graph['scale']['max'];
  var scale_x = w / graph['length'];
  for (var i = 0; i < lines.length; i++) {
    var line = lines[i];
    var x_points = line['x'];
    var y_points = line['y'];
    ctx.strokeStyle = line['colour'];
    ctx.beginPath();
    for (var j = 0; j < x_points.length; j++) {
      var x = (x_points[j] - graph['start']) * scale_x;
      var y = h - y_points[j] * scale_y;
      if (j == 0) ctx.moveTo(x, y);
      else ctx.lineTo(x, y);
    }
    ctx.stroke();
  }
  ctx.restore();
}

