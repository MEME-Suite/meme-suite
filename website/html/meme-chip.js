
function check() {
  if (!$('use_pasted').checked) {
    if ($('sequences').value == '') {
      alert("Please input a file of FASTA formatted sequences.\n");
      return false;
    }
  } else {
    if ($('pasted_sequences').value == '') {
      alert("Please input FASTA formatted sequences.\n");
      return false;
    }
  }
  if ($('motif_db').value == 'upload') {
    if ($('db_upload').value == '') {
      alert("Please input a secondary motif file.\n");
      return false;
    }
  }
  var email = $('email').value;
  var email_confirm = $('email_confirm').value;
  if (!email.indexOf("@")) {
    alert("Please input an email to send the job details to.\n");
    return false;
  }
  if (email != email_confirm) {
    alert("The confirmation email does not match. Please check the email entered.\n");
    return false;
  }
  return true;
}

function upload_secondaries_enable(enable) {
  $('db_upload_div').style.display = (enable ? 'block' : 'none');
}

function pasted_sequences_enable(enable) {
  $('sequences').disabled = enable;
  $('pasted_sequences').style.display = (enable ? 'block' : 'none');
}

function on_page_show() {
  pasted_sequences_enable($('use_pasted').checked);
  upload_secondaries_enable($('motif_db').value == 'upload');
  advanced_options();
}

function on_form_submit() {
  return check();
}

function on_form_reset() {
  return true;
}

function on_ch_db() {
  upload_secondaries_enable($('motif_db').value == 'upload');
}

function advanced_options(enable) {
  var checkbox = $("adv_state");
  if (typeof enable === "undefined") {
    enable = checkbox.checked;
  } else {
    checkbox.checked = enable;
  }
  $("adv_open").style.display = (enable ? "none" : "inline");
  $("adv_close").style.display = (enable ? "inline" : "none");
  $("adv_area").style.display = (enable ? "block" : "none");
}

