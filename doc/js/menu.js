
// set defaults
// configure defaults
var menu_subs = {
  "VERSION": "",
  "URL": "",
  "PREV_VER": "",
  "PREV_URL": "",
  "NOTICES": "",
  "NEWS": "",
  "CONTACT": "",
  "DEV_CONTACT": "MEME Support<meme@nbcr.net>"
};
// menu data defaults
var menu_data = null;

// external files loaded
var menu_data_loaded = false;
var menu_configure_loaded = false;
var menu_page_loaded = false;

var menu_created = false;

// script base
var menu_base = (
  function (filename) {
    var scripts, i, src, src_l, script_l;
    // get all the scripts
    scripts = document.getElementsByTagName('script');
    // try the last script first, as unless this is
    // deferred then it will be the correct one!
    for (i = scripts.length - 1; i >= 0; --i) {
      src = scripts[i].src;
      src_l = src.length;
      fn_l = filename.length;
      if (src.substr(src_l - fn_l) === filename) {
        return src.substr(0, src_l - fn_l);
      }
    }
  }
)("menu.js");


function menu_script_loaded() {
  if (typeof menu_path_loaded === "boolean" && menu_data_loaded
      && menu_configure_loaded && menu_page_loaded && 
      typeof Markdown !== "undefined") make_menu();
}

function load_menu(e) {
  // try to load menu_path.js to determine how to make relative links appear
  var head = document.getElementsByTagName('head')[0];

  // these should always exist
  var style = document.createElement('link');
  style.rel = 'stylesheet';
  style.type = 'text/css';
  style.href = menu_base + '../css/menu.css';
  head.appendChild(style);

  if (typeof menu_path_loaded === "undefined") {
    // unlike the other files this is relative to the html file
    var path_script= document.createElement('script');
    path_script.type= 'text/javascript';
    path_script.src= 'js/menu-path.js';
    head.appendChild(path_script);
  }

  var markdown_script = document.createElement('script');
  markdown_script.type = 'text/javascript';
  markdown_script.src = menu_base + 'Markdown.Converter.js';
  head.appendChild(markdown_script);

  var data_script = document.createElement('script');
  data_script.type = 'text/javascript';
  data_script.src = menu_base + 'menu-data.js';
  head.appendChild(data_script);

  // when configure has not been run, this may not yet exist
  var subin_script = document.createElement('script');
  subin_script.type = 'text/javascript';
  subin_script.src = menu_base + 'menu-configure.js';
  head.appendChild(subin_script);

  // give up waiting and continue with the defaults after 2 seconds
  setTimeout(function() { menu_configure_loaded = true;  menu_script_loaded();}, 2000);
}

function menu_sub_replace(val, re) {
  var match, i, result, offset;
  offset = 0;
  re.lastIndex = 0;
  match = re.exec(val);
  if (match === null) return val;
  result = "";
  while (match) {
    result += val.substring(offset, match.index);
    if (typeof menu_subs[match[1]] === "string") {
      result += menu_subs[match[1]];
    } else {
      result += match[0];
    }
    offset = re.lastIndex;
    match = re.exec(val);
  }
  return result;
}

function menu_sub_data(val, re) {
  var val2, property, i;
  if (typeof re === "undefined") {
    re = /@([A-Z_]+)@/g;
  }
  if (typeof val === "object") {
    if (val instanceof Array) {
      for (i = 0; i < val.length; i++) {
        val2 = val[i];
       if (typeof val2 === "string") {
          val[i] = menu_sub_replace(val2, re);          
        } else if (typeof val2 === "object") {
          menu_sub_data(val2, re);
        }
      }
    } else {
      for (property in val) {
        if (val.hasOwnProperty(property)) {
          val2 = val[property];
          if (typeof val2 === "string") {
            val[property] = menu_sub_replace(val2, re);
          } else if (typeof val2 === "object") {
            menu_sub_data(val2, re);
          }
        }
      }
    }
  }
}

function make_menu() {
  "use strict";
  var i, j, allow_server, server_absolute, path_prefix, is_server, open_topic, is_open;
  var _body, container, header, prev_link, topic, subtopics, measure_box, subtopic, link, popup, iframe;
  var closed_arrow, open_arrow;
  var data_header, data_topics, data_topic, data_subtopics, data_subtopic;
  var all_spans;
  var jobs, job_topics, job, job_date;
  if (menu_created) return;
  menu_created = true;
  // declare defaults for menu_path.js
  if (typeof menu_path_prefix === "string") {
    path_prefix = menu_path_prefix;
  } else {
    path_prefix = "";
  }
  if (typeof menu_is_server === "boolean") {
    is_server = menu_is_server;
  } else {
    is_server = false;
  }

  // check for data
  if (menu_data === null) return; 
  // recursively iterate over menu data and make substutitions
  menu_sub_data(menu_data);
  // substitute in the version string
  if (menu_subs["VERSION"] !== "") {
    all_spans = document.getElementsByTagName("span");
    for (i = 0; i < all_spans.length; i++) {
      if (/\bversion_string\b/.test(all_spans[i].className)) {
        all_spans[i].innerHTML = "";
        all_spans[i].appendChild(document.createTextNode(menu_subs["VERSION"]));
      }
    }
  }

  // check cookies for open topics
  open_topic = read_open_menu_topics();

  // get the container
  _body = document.getElementsByTagName("body")[0];
  container = document.createElement("div");
  container.className = "menu_container";
  _body.insertBefore(container, _body.firstChild);

  // make a popup for displaying the information
  popup = document.createElement("div");
  popup.className = "menu_info";
  popup.id = "menu_info";
  container.appendChild(popup);
  // make an iframe for loading download links
  iframe = document.createElement("iframe");
  iframe.className = "menu_frame";
  iframe.name = "_hidden";
  container.appendChild(iframe);

  if (is_server) {
    allow_server = true;
    server_absolute = false;
  } else if (menu_subs["URL"] !== "") {
    allow_server = true;
    server_absolute = true;
  } else {
    allow_server = false;
    server_absolute = true;
  }

  // create title
  data_header = menu_data["header"];
  header = document.createElement("a");
  header.className = "menu_header";
  header.appendChild(document.createTextNode(data_header["title"]));
  header.href = path_prefix + (is_server ? data_header["web_url"] : data_header["doc_url"]);
  container.appendChild(header);

  // loop over topics
  data_topics = menu_data["topics"];
  // add jobs
  if (is_server) {
    jobs = read_recent_jobs(menu_subs["VERSION"]);
    var locale = "en";
    if (navigator.language) {
      locale = navigator.language; // standard way
    } else if (navigator.userLanguage) {
      locale = navigator.userLanguage; // IE way
    }
    var last_date = new Date(); last_date.setHours(0,0,0,0);
    job_topics = [];
    for (j = 0; j < jobs.length; j++) {
      job = jobs[j];
      var when = new Date(job["when"]);
      var job_date = new Date(job["when"]); job_date.setHours(0,0,0,0);
      if (job_date.getTime() != last_date.getTime()) {
        job_topics.push({
          "title": when.toLocaleDateString(locale, {weekday: "long", month: "long", day: "numeric"}),
          "divider": true
        });
        last_date = job_date;
      }
      job_topics.push(
        {
          "title": job["program"] + " (" + when.toLocaleTimeString(locale, {hour: "numeric", minute: "numeric"}) + ")",
          "url": "info/status?service=" + job["service"] + "&id=" + job["id"],
          "server": true,
          "job": job
        }
      );
    }
    if (jobs.length > 0) {
      job_topics.push(
        {
          "title": "Clear all",
          "info": "Clear the list of jobs.",
          "url": "javascript:clear_jobs()",
          "server": true,
          "absolute": true
        }
      );
      data_topics.push(
        {
          "title": "Recent Jobs", 
          "info": "The recent jobs you have run from this web browser.", 
          "topics": job_topics
        }
      );
    }
  }
  for (i = 0; i < data_topics.length; i++) {
    data_topic = data_topics[i];
    is_open = open_topic[""+i];
    if (data_topic["server"] && !allow_server) continue;
    if (data_topic["local"] && is_server) continue;
    // make a menu item
    topic = document.createElement("div");
    topic.className = "menu_topic" + (is_open ? " open" : "");
    topic.setAttribute("data-info", data_topic["info"]);
    topic.setAttribute("data-id", ""+i);
    // add some arrows
    closed_arrow = document.createElement("div");
    closed_arrow.className = "menu_arrow closed";
    closed_arrow.appendChild(document.createTextNode("\u25B6"));
    topic.appendChild(closed_arrow);
    open_arrow = document.createElement("div");
    open_arrow.className = "menu_arrow open";
    open_arrow.appendChild(document.createTextNode("\u25BC"));
    topic.appendChild(open_arrow);
    // add the title
    topic.appendChild(document.createTextNode(data_topic["title"]));
    // add the click handler
    topic.addEventListener('click', menu_toggle, false);
    topic.addEventListener('mouseover', menu_show_info, false);
    topic.addEventListener('mouseout', menu_hide_info, false);
    // add the topic
    container.appendChild(topic);
    // get subtopics
    data_subtopics = data_topic["topics"];
    if (typeof data_subtopics !== "object") continue;
    // process sub-topics
    subtopics = document.createElement("div");
    subtopics.className = "menu_subtopics";
    if (!is_open) subtopics.style.maxHeight = 0;
    measure_box = document.createElement("div");

    for (j = 0; j < data_subtopics.length; j++) {
      data_subtopic = data_subtopics[j];
      if (data_subtopic["server"] && !allow_server) continue;
      if (data_subtopic["local"] && is_server) continue;
      if (typeof data_subtopic["show_test"] === "function") {
        if (!data_subtopic["show_test"](is_server, menu_subs)) continue;
      }
      // create the subtopic
      if (data_subtopic["divider"]) {
        subtopic = document.createElement("div");
        subtopic.className = "menu_divider";
      } else {
        if  (data_subtopic["url"]) {
          subtopic = document.createElement("a");
          if (data_subtopic["absolute"]) {
            subtopic.href = data_subtopic["url"];
          } else if (data_subtopic["server"]) {
            subtopic.href = (server_absolute ? menu_subs["URL"] + "/" : path_prefix) + data_subtopic["url"];
          } else {
            subtopic.href = path_prefix + data_subtopic["url"];
          }
          if (data_subtopic["target"]) {
            subtopic.target = data_subtopic["target"];
          }
        } else {
          subtopic = document.createElement("div");
        }
        subtopic.className = "menu_subtopic";
        
        if (data_subtopic["job"]) {
          var job = data_subtopic["job"];
          subtopic.setAttribute("data-program", job["program"]);
          subtopic.setAttribute("data-when", job["when"]);
          subtopic.setAttribute("data-expiry", job["expiry"]);
          if (job["description"]) {
            subtopic.setAttribute("data-description", job["description"]);
          }
        } else if (data_subtopic["info"]) {
          subtopic.setAttribute("data-info", data_subtopic["info"]);
        }
        subtopic.addEventListener('mouseover', menu_show_info, false);
        subtopic.addEventListener('mouseout', menu_hide_info, false);
      }
      subtopic.appendChild(document.createTextNode(data_subtopic["title"]));
      // add the subtopic
      measure_box.appendChild(subtopic);
    }
    subtopics.appendChild(measure_box);
    container.appendChild(subtopics);
    if (is_open) {
      subtopics.style.maxHeight = (subtopics.firstChild.clientHeight + 1) + "px";
    }
  }
  
  // add a link to the previous version
  if (menu_subs["PREV_URL"] !== "" && menu_subs["PREV_VER"] !== "") {
    prev_link = document.createElement("a");
    prev_link.className = "menu_previous";
    prev_link.appendChild(document.createTextNode("\u21AA Previous version " + menu_subs["PREV_VER"]));
    prev_link.href = menu_subs["PREV_URL"];
    container.appendChild(prev_link);
  }

  if (is_server) {
    check_notices([{
          "url": path_prefix + menu_subs["NOTICES"],
          "cookie": "meme_notice_dismiss_date",
          "important": true
        }, {
          "url": path_prefix + menu_subs["NEWS"],
          "cookie": "meme_news_dismiss_date",
          "important": false
        }]);
  }
}

function version_string(default_value) {
  if (menu_subs["VERSION"] === "") {
    if (typeof default_value === "undefined") default_value = "";
    document.write('<span class="version_string">' + default_value + '</span>');
  } else {
    document.write(menu_subs["VERSION"]);
  }
}

function menu_toggle(e) {
  var subtopics, id, open_topics;
  open_topics = read_open_menu_topics();
  id = this.getAttribute("data-id");
  subtopics = this.nextSibling;
  if (subtopics && !/\bmenu_subtopics\b/.test(subtopics.className)) {
    subtopics = null;
  }
  if (subtopics && !/\banimate\b/.test(subtopics.className)) {
    subtopics.className += " animate";
  }
  if (/\bopen\b/.test(this.className)) {
    open_topics[id] = false;
    this.className = this.className.replace(/\s*\bopen\b/, "");
    if (subtopics) subtopics.style.maxHeight = "0";
  } else {
    open_topics[id] = true;
    this.className += " open";
    if (subtopics) subtopics.style.maxHeight = (subtopics.firstChild.clientHeight + 1) + "px";
  }
  write_open_menu_topics(open_topics);
}

function menu_show_info(e) {
  var popup, rect, myX, myY;
  var program, date_when, date_expiry, description;
  var table, row, cell;
  popup = document.getElementById("menu_info");
  if (!popup) return;
  popup.innerHTML = "";
  if (this.hasAttribute("data-info")) {
    popup.appendChild(document.createTextNode(this.getAttribute("data-info")));
  } else if (this.hasAttribute("data-program") && this.hasAttribute("data-when") && this.hasAttribute("data-expiry")) {
    program = this.getAttribute("data-program"); 
    date_when = new Date(parseInt(this.getAttribute("data-when"), 10));
    date_expiry = new Date(parseInt(this.getAttribute("data-expiry"), 10));
    description = null;
    if (this.hasAttribute("data-description")) {
      description = this.getAttribute("data-description");
    }
    table = document.createElement("table");
    // add program row
    row = table.insertRow(-1);
    cell = document.createElement("th");
    cell.appendChild(document.createTextNode("Program:"));
    row.appendChild(cell);
    cell = document.createElement("td");
    cell.appendChild(document.createTextNode(program));
    row.appendChild(cell);
    // add program row
    row = table.insertRow(-1);
    cell = document.createElement("th");
    cell.appendChild(document.createTextNode("Started:"));
    row.appendChild(cell);
    cell = document.createElement("td");
    cell.appendChild(document.createTextNode(date_when.toLocaleString()));
    row.appendChild(cell);
    // add program row
    row = table.insertRow(-1);
    cell = document.createElement("th");
    cell.appendChild(document.createTextNode("Expires:"));
    row.appendChild(cell);
    cell = document.createElement("td");
    cell.appendChild(document.createTextNode(date_expiry.toLocaleString()));
    row.appendChild(cell);
    if (description != null) {
      // add program row
      row = table.insertRow(-1);
      cell = document.createElement("th");
      cell.appendChild(document.createTextNode("Description:"));
      row.appendChild(cell);
      cell = document.createElement("td");
      cell.appendChild(document.createTextNode(description));
      row.appendChild(cell);
    }
    popup.appendChild(table);
  } else {
    return;
  }
  rect = this.getBoundingClientRect();
  // see below for the explaination of the -5.
  myX = rect.left + ((typeof window.pageXOffset !== "undefined") ?
      window.pageXOffset : document.body.scrollLeft) - 5;
  // I have no idea why, but by setting the element to be absolutely positioned
  // 80px down the page it adds an extra 80px so it's now showing 160px from the
  // original position. Needless to say the -80 is a hack which I intend
  // to remove when I figure out why it's happening.
  myY = rect.top + ((typeof window.pageYOffset !== "undefined") ?
      window.pageYOffset : document.body.scrollTop) - 80;

  popup.style.top = myY + "px";
  popup.style.left = (myX + this.clientWidth + 5) + "px";
  popup.style.visibility = "visible";
}

function menu_hide_info(e) {
  popup = document.getElementById("menu_info");
  if (!popup) return;
  popup.style.visibility = "hidden";
}

function read_open_menu_topics() {
  var cookie_re, match, open_topics, topics, i;
  cookie_re = /^(?:.*;)?\s*meme_open_menu_topics\s*=([^;]*)(?:;.*)?$/;
  open_topics = {};
  if (match = cookie_re.exec(document.cookie)) {
    topics = unescape(match[1]).split(/\s+/);
    for (i = 0; i < topics.length; i++) {
      open_topics[topics[i]] = true;
    }
  }
  return open_topics;
}

function write_open_menu_topics(open_topics) {
  var topics, topic;
  topics = [];
  for (topic in open_topics) {
    if (open_topics.hasOwnProperty(topic) && open_topics[topic]) {
      topics.push(topic);
    }
  }
  document.cookie = "meme_open_menu_topics=" + escape(topics.join(" ")) + "; path=/";
}

/*
 * Looks up the local storage key "jobs" which should contain the
 * following json structure:
 * {
 *  "version_str_1": [
 *   {
 *    "service": "Service name",
 *    "id": "job identifier",
 *    "program": "Human readable program name"
 *    "when": "UTC date string",
 *    "expiry": "UTC date string",
 *   }, {
 *    ... as above ..
 *   }
 *  ],
 *  "version_str_2": ...as above...
 * }
 *
 */
function read_recent_jobs(target_version) {
  var jobs_json, jobs_all, jobs_version, version, i, job, now, updated;
  // check for local storage support
  try {
    if (!('localStorage' in window && window['localStorage'] !== null)) return [];
  } catch (e) {
    return [];
  }
  // check for JSON support
  if (!window.JSON) return [];
  // get the jobs for all versions as a JSON string
  jobs_json = localStorage.getItem("jobs");
  if (jobs_json === null) return [];
  // convert to javascript object
  jobs_all = JSON.parse(jobs_json);
  // eliminate all expired jobs
  updated = false;
  now = new Date();
  for (version in jobs_all) {
    if (jobs_all.hasOwnProperty(version)) {
      jobs_version = jobs_all[version];
      for (i = 0; i < jobs_version.length; i++) {
        job = jobs_version[i];
        expiryDate = new Date(job["expiry"]);
        if (expiryDate < now) {
          updated = true;
          localStorage.removeItem(job["id"]);
          jobs_version.splice(i, 1);
          i--; // reprocess this index
        }
      }
      // MDN says I can do this for the current property of the iteration
      if (jobs_version.length === 0) delete jobs_all[version];
    }
  }
  if (updated) {
    localStorage.setItem("jobs", JSON.stringify(jobs_all));
  }
  // get the jobs for this version
  jobs_version = jobs_all[target_version];
  return (jobs_version ? jobs_version : []);
}

function clear_jobs() {
  // check for local storage support
  try {
    if (!('localStorage' in window && window['localStorage'] !== null)) return [];
  } catch (e) {
    return [];
  }
  localStorage.clear();
}

function check_notices(sources) {
  "use strict";
    var xmlhttp, source, url, cookie_name, important;
    source = sources.shift();
    url = source["url"];
    cookie_name = source["cookie"];
    important = source["important"];
    console.log(url);
    console.log(cookie_name);
    console.log(important);
    try {
      xmlhttp = new XMLHttpRequest();
    } catch (e) {
      return;
    }
    xmlhttp.open("GET", url, true);
    xmlhttp.onreadystatechange = function() {
      "use strict";
      var cookie_re, match, last_modified, seen_and_dismissed;
      if (xmlhttp.readyState === 4) {
        if (xmlhttp.status === 200) {
          last_modified = new Date(xmlhttp.getResponseHeader("Last-Modified"));
          cookie_re = RegExp("^(?:.*;)?\\s*"+cookie_name+"\\s*=([^;]*)(?:;.*)?$");
          if ((match = cookie_re.exec(document.cookie)) !== null) {
            seen_and_dismissed = new Date(parseInt(match[1], 10));
            if (seen_and_dismissed >= last_modified) {
              // try next source
              if (sources.length > 0) check_notices(sources);
              return;
            }
          }
          // found a source to show
          make_notification(last_modified, xmlhttp.responseText, cookie_name, important);
        } else {
          // try next source
          if (sources.length > 0) check_notices(sources);
        }
      }
    };
    xmlhttp.send(null);

}

function make_notification(last_updated_date, message, cookie_name, important) {
  var _body, notice_area, notice_box, dismiss_button, notice, timestamp, converter;
  _body = document.getElementsByTagName("body")[0];
  notice_area = document.createElement("div");
  notice_area.className = "notice_area" + (important ? " important" : "");
  notice_area.setAttribute("data-cookie-name", cookie_name);
  _body.appendChild(notice_area);
  notice_box = document.createElement("div");
  notice_box.className = "notice";
  notice_area.appendChild(notice_box);
  dismiss_button = document.createElement("div");
  dismiss_button.className = "notice_dismiss_button";
  dismiss_button.appendChild(document.createTextNode("Hide this message"));
  dismiss_button.addEventListener("click", remove_notification, false);
  notice_box.appendChild(dismiss_button);
  timestamp = document.createElement("div");
  timestamp.className = "notice_timestamp";
  timestamp.appendChild(document.createTextNode("Posted: "));
  timestamp.appendChild(document.createTextNode(last_updated_date.toLocaleString()));
  notice_box.appendChild(timestamp);
  converter = new Markdown.Converter();
  notice = document.createElement("span");
  notice.innerHTML = converter.makeHtml(message);
  notice_box.appendChild(notice);
}

function remove_notification(e) {
  "use strict";
  var elem, important, cookie_name, now, expiry;
  elem = this;
  elem.removeEventListener("click", remove_notification, false);
  while (elem && !/\bnotice_area\b/.test(elem.className)) elem = elem.parentNode;
  if (elem && elem.parentNode) elem.parentNode.removeChild(elem);
  important = /\bimportant\b/.test(elem.className);
  cookie_name = elem.getAttribute("data-cookie-name");
  now = new Date();
  // date when unimportant messages are shown again.
  expiry = new Date(now.getTime() + (30 * 24 * 60 * 60 * 1000)); // 1 month
  // note that cookies for important messages always expire with the session
  document.cookie = cookie_name + "=" + now.getTime() + 
    (important ? "" : "; expires=" + expiry.toGMTString()) +  "; path=/";
}

load_menu();
window.addEventListener('load', function() {menu_page_loaded = true; menu_script_loaded(); }, false);
