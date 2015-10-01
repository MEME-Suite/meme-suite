
var sequences = null;

function register_component(id, element, controler) {
  "use strict";
  if (id == "sequences") {
    sequences = controler;
  }
}

function add_psm() {
  "use strict";
  var tbody = $("psm_rows");
  var main_row = $("psm_main_row");
  var new_row = main_row.cloneNode(true);
  new_row.id = "";
  // reset inputs
  var inputs, options, i, j, groups;
  var num = tbody.rows.length + 1;
  var name_re = /^psm_1(.*)$/;
  inputs = new_row.querySelectorAll("input");
  for (i = 0; i < inputs.length; i++) {
    if (inputs[i].type == "checkbox") {
      inputs[i].checked = inputs[i].defaultChecked;
    } else {
      inputs[i].value = inputs[i].defaultValue;
    }
    if ((groups = name_re.exec(inputs[i].name)) != null) {
      inputs[i].name = "psm_" + num + groups[1];
    }
  }
  inputs = new_row.querySelectorAll("select");
  for (i = 0; i < inputs.length; i++) {
    if ((groups = name_re.exec(inputs[i].name)) != null) {
      inputs[i].name = "psm_" + num + groups[1];
    }
    options = inputs[i].querySelectorAll("select option");
    for (j = 0; j < options.length; j++) {
      options[j].selected = options[j].defaultSelected;
    }
  }
  // add the row
  tbody.appendChild(new_row);
}

function remove_psm() {
  "use strict";
  var tbody = $("psm_rows");
  if (tbody.rows.length > 1) {
    tbody.deleteRow(-1);
  }
}

function check() {
  "use strict";
  if (sequences != null) {
    if (!sequences.check()) return false;
  }
  if (!check_job_details()) return false;
  if (!check_int_range("minimum motif width", "minw", 7,
        "maximum motif width", "maxw", 7, 2, 300)) return false;
  return true;
}


function options_changed() {
  if (!/^\s*5\s*$/.test($("occurs").value)) return true;
  if (!/^\s*7\s*$/.test($("minw").value)) return true;
  if (!/^\s*7\s*$/.test($("maxw").value)) return true;
  if ($("single_per_mass").checked) return true;
  if (!$("purge_enable").checked) return true;
  if (!/^\s*150\s*$/.test($("purge").value)) return true;
  return false;
}

function options_reset(evt) {
  $("occurs").value = 5;
  $("minw").value = 7;
  $("maxw").value = 7;
  $("single_per_mass").checked = false;
  $("purge_enable").checked = true;
  var purge = $("purge");
  purge.disabled = false;
  purge.value = 150;
}

function fix_reset() {
}

function on_form_submit(evt) {
  if (!check()) {
    evt.preventDefault();
  }
}

function on_form_reset(evt) {
  window.setTimeout(function(evt) {
    fix_reset();
  }, 50);
}

function on_load() {
}

// add a load
(function() {
  "use strict";
  window.addEventListener("load", function load(evt) {
    "use strict";
    window.removeEventListener("load", load, false);
    on_load();
  }, false);
})();

