
var sequences = null;
var control_sequences = null;
var motifs = null;
var background = null;

function register_component(id, element, controler) {
  "use strict";
  if (id == "sequences") {
    sequences = controler;
  } else if (id == "control_sequences") {
    control_sequences = controler;
  } else if (id == "motifs") {
    motifs = controler;
  } else if (id == "background") {
    background = controler;
  }
}

function check() {
  "use strict";
  var alphabet;
  if (sequences != null) {
    if (!sequences.check()) return false;
    alphabet = sequences.get_alphabet();
  } else {
    alphabet = AlphType.DNA | AlphType.RNA | AlphType.PROTEIN;
  }
  if ($("generate_off").checked) {
    if (control_sequences != null && !control_sequences.check(alphabet)) return false;
  }
  if (motifs != null && !motifs.check(alphabet)) return false;
  if (!check_num_value("sequence match threshold", "pwm_threshold", null, null, 1)) return false;
  if (!check_num_value("motif match threshold", "pvalue_threshold", 0, 1, 0.0002)) return false;
  if (!check_num_value("p-value report threshold", "pvalue_report_threshold", 0, 1, 0.05)) return false;
  if (!check_job_details()) return false;
  if (background != null && !background.check(alphabet)) return false;
  return true;
}

function options_changed() {
  if (background != null && background.changed()) return true;
  if (!/^\s*0.05\s*$/.test($("pvalue_report_threshold").value)) return true;
  return false;
}

function options_reset(evt) {
  //reset options
  if (background != null) background.reset();
  $("pvalue_threshold").value = 0.0002;
  $("pvalue_report_threshold").value = 0.05;
  $("pwm_threshold").value = 1;
}

function fix_reset() {
  on_ch_generate();
  on_ch_scoring();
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

function on_ch_generate() {
  $('control').style.display = $('generate_off').checked ? 'block' : 'none';
}

function on_ch_method() {
  var method_value = $('method').value;
  //$('scoring_area').style.display = /(fisher)/.test(method_value) ? 'block' : 'none';
}

function on_ch_method() {
  var method_value = $('method').value;
  $('fisher_pwm_area').style.display = /(fisher)/.test(method_value) ? 'block' : 'none';
}

function on_ch_scoring() {
  var scoring_value = $('scoring').value;
  $('hits_area').style.display = /(totalhits)/.test(scoring_value) ? 'block' : 'none';
}

function on_load() {
  // add listeners for the control generation mode
  $("generate_off").addEventListener("click", on_ch_generate, false);
  $("generate_on").addEventListener("click", on_ch_generate, false);
  // add listener to the form to check the fields before submit
  $("ame_form").addEventListener("submit", on_form_submit, false);
  $("ame_form").addEventListener("reset", on_form_reset, false);
  $("method").addEventListener("change", on_ch_method, false);
  $("scoring").addEventListener("change", on_ch_scoring, false);
  on_ch_scoring();
  on_ch_method();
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
