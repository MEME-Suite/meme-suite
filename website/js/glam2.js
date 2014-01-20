
function options_changed() {
  var min_seqs = +($('min_seqs').value);
  var initial_cols = +($('initial_cols').value);
  var min_cols = +($('min_cols').value);
  var max_cols = +($('max_cols').value);
  var pseudo_del = +($('pseudo_del').value);
  var pseudo_nodel = +($('pseudo_nodel').value);
  var pseudo_ins = +($('pseudo_ins').value);
  var pseudo_noins = +($('pseudo_noins').value);
  var replicates = +($('replicates').value);
  var max_iter = +($('max_iter').value);
  if (typeof min_seqs !== "number" || isNaN(min_seqs) || min_seqs != 2) return true;
  if (typeof initial_cols !== "number" || isNaN(initial_cols) || initial_cols != 20) return true;
  if (typeof min_cols !== "number" || isNaN(min_cols) || min_cols != 2) return true;
  if (typeof max_cols !== "number" || isNaN(max_cols) || max_cols != 50) return true;
  if (typeof pseudo_del !== "number" || isNaN(pseudo_del) || pseudo_del != 0.1) return true;
  if (typeof pseudo_nodel !== "number" || isNaN(pseudo_nodel) || pseudo_nodel != 2) return true;
  if (typeof pseudo_ins !== "number" || isNaN(pseudo_ins) || pseudo_ins != 0.02) return true;
  if (typeof pseudo_noins !== "number" || isNaN(pseudo_noins) || pseudo_noins != 1) return true;
  if (typeof replicates !== "number" || isNaN(replicates) || replicates != 10) return true;
  if (typeof max_iter !== "number" || isNaN(max_iter) || max_iter != 2000) return true;
  if ($("norc").checked) return true;
  if ($("shuffle").checked) return true;
  if (!$("embed").checked) return true;
  return false;
}

function options_reset(evt) {
  stop_evt(evt);
  if (!options_changed()) return;
  if (!confirm("Reset the advanced options to the defaults?")) return;
  $("min_seqs").value = 2;
  $("initial_cols").value = 20;
  $("min_cols").value = 2;
  $("max_cols").value = 50;
  $("pseudo_del").value = 0.1;
  $("pseudo_nodel").value = 2.0;
  $("pseudo_ins").value = 0.02;
  $("pseudo_noins").value = 1.0;
  $("replicates").value = 10;
  $("max_iter").value = 2000;
  $("norc").checked = false;
  $("shuffle").checked = false;
  $("embed").checked = true;
}

function options_check() {
  //TODO check values
  var min_seqs = +($('min_seqs').value);
  var initial_cols = +($('initial_cols').value);
  var min_cols = +($('min_cols').value);
  var max_cols = +($('max_cols').value);
  var pseudo_del = +($('pseudo_del').value);
  var pseudo_nodel = +($('pseudo_nodel').value);
  var pseudo_ins = +($('pseudo_ins').value);
  var pseudo_noins = +($('pseudo_noins').value);
  var replicates = +($('replicates').value);
  var max_iter = +($('max_iter').value);
  if (typeof min_seqs !== "number" || isNaN(min_seqs) || min_seqs < 2) {
    alert('Please input a whole number \u2265 2 for the ' +
        'minimum aligned sequences. A typical value would be 2.\n');
    return false;
  }
  if (typeof initial_cols !== "number" || isNaN(initial_cols) || initial_cols < 2) {
    alert('Please input a whole number \u2265 2 for the ' +
        'initial aligned columns. A typical value would be 20.\n');
    return false;
  }
  if (typeof min_cols !== "number" || isNaN(min_cols) || min_cols < 2) {
    alert('Please input a whole number \u2265 2 for the ' +
        'minimum aligned columns. A typical value would be 2.\n');
    return false;
  }
  if (typeof max_cols !== "number" || isNaN(max_cols) || max_cols < 2) {
    alert('Please input a whole number \u2265 2 for the ' +
        'maximum aligned columns. A typical value would be 50.\n');
    return false;
  }
  if (min_cols > max_cols) {
    alert('Please input a whole number \u2265 2 for the ' +
        'maximum aligned columns which is also \u2265 the minimum aligned ' +
        'columns (' + min_cols + ').\n');
    return false;
  }
  if (initial_cols < min_cols || initial_cols > max_cols) {
    alert('Please input a whole number for the initial aligned columns which ' +
        ' is between or equal to the minimum (' + min_cols + ') and maximum (' +
          max_cols + ') aligned columns.\n');
  }
  if (typeof pseudo_del !== "number" || isNaN(pseudo_del) || pseudo_del <= 0) {
    alert('Please input a number > 0 for the deletion pseudocounts. A ' +
        'typical value would be 0.1.\n');
    return false;
  }
  if (typeof pseudo_nodel !== "number" || isNaN(pseudo_nodel) || pseudo_nodel <= 0) {
    alert('Please input a number > 0 for the no-deletion pseudocounts. A ' +
        'typical value would be 2.\n');
    return false;
  }
  if (typeof pseudo_ins !== "number" || isNaN(pseudo_ins) || pseudo_ins <= 0) {
    alert('Please input a number > 0 for the insertion pseudocounts. A ' +
        'typical value would be 0.02.\n');
    return false;
  }
  if (typeof pseudo_noins !== "number" || isNaN(pseudo_noins) || pseudo_noins <= 0) {
    alert('Please input a number > 0 for the no-insertion pseudocounts. A ' +
        'typical value would be 1.\n');
    return false;
  }
  if (typeof replicates !== "number" || isNaN(replicates) || replicates < 1 || replicates > 100) {
    alert('Please input a whole number \u2265 1 and \u2264 100 for the ' +
        'number of replicates. A typical value would be 10.\n');
    return false;
  }
  if (typeof max_iter !== "number" || isNaN(max_iter) || max_iter < 1 || max_iter > 1000000) {
    alert('Please input a whole number \u2265 1 and \u2264 1000000 for the ' +
        'number of iterations without improvement. A typical value would be 2000.\n');
    return false;
  }
  return true;
}

function register_component(name, component) {

}

function check() {
  "use strict";
  /*
  //TODO integrate with component to check
  if (!$('use_pasted').checked) {
    if ($('sequences').value == '') {
      alert("Please input a file of FASTA formatted sequences.\n");
      return false;
    } else if ($('sequences').fasta_error) {
      alert("Please correct errors in the file of FASTA formatted sequences.");
      return false;
    } else if ($('sequences').fasta_warning) {
      if (!confirm("There are warnings for the file of FASTA formatted sequences. Continue anyway?")) {
        return false;
      }
    }
  } else {
    if ($('pasted_sequences').value == '') {
      alert("Please input FASTA formatted sequences.\n");
      return false;
    } else if ($('pasted_sequence').fasta_error) {
      alert("Please correct errors in the input FASTA formatted sequences.");
      return false;
    } else if ($('pasted_sequence').fasta_warning) {
      if (!confirm("There are warnings for the input FASTA formatted sequences. Continue anyway?")) {
        return false;
      }
    }
  }
  var email = $('email').value;
  var email_confirm = $('email_confirm').value;
  if (email.indexOf("@") === -1) {
    alert("Please input an email to send the job details to.\n");
    return false;
  }
  if (email != email_confirm) {
    alert("The confirmation email does not match. Please check the email entered.\n");
    return false;
  }
  */
  return options_check();
}
function pasted_sequences_enable(enable) {
  //$('sequences').disabled = enable;
 // $('pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function on_page_show() {
  //pasted_sequences_enable($('use_pasted').checked);
}

function on_form_submit() {
  return check();
}

function on_form_reset() {
  /*
  pos_file = $("sequences");
  pos_text = $("pasted_sequences");
  setTimeout(function() {
    if ("fireEvent" in pos_file) {
      pos_file.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      pos_file.dispatchEvent(evt);
    }
    if ("fireEvent" in pos_text) {
      pos_text.fireEvent("onchange");
    } else {
      var evt = document.createEvent("HTMLEvents");
      evt.initEvent("change", false, true);
      pos_text.dispatchEvent(evt);
    }
    pasted_sequences_enable($('use_pasted').checked);
  }, 100);
  */
  return true;
}

function setup_fasta_checks() {
  "use strict";
  /*
  var pos_file, pos_text, data;
  pos_file = $("sequences");
  pos_text = $("pasted_sequences");
  data = {};
  setup_fasta_debug(pos_file, data);
  setup_fasta_debug(pos_text, data);
  */
}

