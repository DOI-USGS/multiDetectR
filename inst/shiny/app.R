# multiDetectR Shiny front end
#
# A graphical wrapper around multiDetectR::allocate() so non-R users can apply
# the closed-form allocation rule. Per the target journal's requirement that a
# graphical interface be able to export a reproducible script, the app includes
# a "Download R script" button that writes a standalone .R file reproducing the
# current design.
#
# Launch with multiDetectR::run_app(), or from this directory with
# shiny::runApp().

library(shiny)
library(DT)
library(multiDetectR)

max_levels <- 8L
max_targets <- 20L

## Default per-unit costs for a depth, outermost unit first. Up to three levels
## this is 200, 20, 2 (tenfold steps). Deeper surveys spread the costs evenly
## on a log scale between 200 and 2, so the default budget still buys at least
## one unit at level 1 at every depth the slider allows.
default_costs <- function(d) {
  if (d <= 3L) return(10^(seq(d, 1) - 1) * 2)
  signif(2 * 100^((seq(d, 1) - 1) / (d - 1)), 2)
}

## USGS Applications header and footer templates (common.css/custom.css and the
## logo live under www/, which Shiny serves at the app root). Read them as HTML
## and inject around the main content, following the USGS age-subsampling-
## simulation project's layout. runApp() sets the working directory to the app
## directory, so these relative paths resolve.
header_content <- paste(readLines("header.txt", warn = FALSE), collapse = "\n")
footer_content <- paste(readLines("footer.txt", warn = FALSE), collapse = "\n")

## ---------------------------------------------------------------------------
## Plain-language / jargon switch.
##
## jx(plain, tech) returns HTML holding BOTH wordings.
## A CSS rule keyed to the <body> class "jargon-on" shows one and hides the
## other, so labels, table headers, and help text switch instantly in the
## browser with no server round trip.
## Plain wording is the default (switch off).
## It keeps the technical term in parentheses after each common name in labels
## and table headers, but prose uses the common names alone.
## Text built on the server (headlines, plot labels) reads input$jargon
## directly instead.
##
## Writing conventions for the text below (see paper/richie_writing_style/):
## one sentence per source line, Oxford comma, no em-dashes, active voice,
## numbers under 11 as words, and terms defined on first use.
## Plain wording also follows these readability rules: short sentences, a
## concrete example before an abstract idea, and "unit", "level", and "target"
## defined once in the Overview.
## ---------------------------------------------------------------------------
jx <- function(plain, tech) {
  sprintf('<span class="jx-plain">%s</span><span class="jx-tech">%s</span>',
          plain, tech)
}

## Shared vocabulary, so every tab names the same quantity the same way.
## i is the level index shown in the technical wording (default "i").
lab_theta <- function(i = "i") {
  jx(sprintf("Detection chance (&theta;<sub>%s</sub>)", i),
     sprintf("&theta;<sub>%s</sub> (detectability)", i))
}
lab_cost <- function(i = "i") {
  jx(sprintf("Cost per unit (<i>c</i><sub>%s</sub>)", i),
     sprintf("<i>c</i><sub>%s</sub> (unit cost)", i))
}
lab_n <- function(i = "i") {
  jx(sprintf("Number to take (<i>n</i><sub>%s</sub>)", i),
     sprintf("<i>n</i><sub>%s</sub> (count)", i))
}
lab_h <- jx("Detection strength per unit (<i>h</i><sub>i</sub>)",
            "<i>h</i><sub>i</sub> (hazard, nats)")
lab_kappa <- jx("Cost per unit of detection strength (&kappa;<sub>i</sub>)",
                "&kappa;<sub>i</sub> (price/nat)")

## Level heading used above each level's inputs.
## Level 1 is the outermost unit (the one you report on); level d is the
## innermost.
level_label <- function(i, d) {
  if (d == 1L) {
    return(HTML(jx("Level 1 (the only level)", "Level 1 (the only level)")))
  }
  if (i == 1L) {
    return(HTML(jx(
      sprintf("Level %d: outermost unit, the one you report on", i),
      sprintf("Level %d: outermost (reporting)", i))))
  }
  if (i == d) {
    return(HTML(jx(sprintf("Level %d: innermost unit", i),
                   sprintf("Level %d: innermost", i))))
  }
  HTML(sprintf("Level %d", i))
}

## How a goal and a yes/no flag are worded in the "inputs used" tables.
goal_label <- function(goal) {
  if (identical(goal, "detection")) {
    jx("Chance of detecting the target (detection)", "Maximize detection")
  } else {
    jx("Number of positive samples (count)", "Maximize count")
  }
}
yes_no <- function(x) if (isTRUE(x)) "yes" else "no"

## Radio-button choices that carry both wordings.
goal_choices <- function() {
  list(
    names = list(
      HTML(jx("Get the best chance of finding the target (detection)",
              "Maximize detection")),
      HTML(jx("Get the most positive samples (count)",
              "Maximize count"))),
    values = c("detection", "count"))
}
problem_choices <- function() {
  list(
    names = list(
      HTML(jx("I have a budget: get the best chance of detection (fixed budget)",
              "Fixed budget \u2192 maximize detection")),
      HTML(jx(paste0("I need a target chance of detection: ",
                     "find the lowest cost (fixed detection)"),
              "Fixed detection \u2192 minimize budget"))),
    values = c("budget", "P_target"))
}

ui <- fluidPage(
  tags$style(type = "text/css", "
    .container-fluid { padding: 0; }
    /* Jargon switch: plain wording by default, technical when body.jargon-on. */
    .jx-tech { display: none; }
    body.jargon-on .jx-tech { display: inline; }
    body.jargon-on .jx-plain { display: none; }
    #jargon-switch { float: right; margin-top: 18px; padding: 4px 10px;
                     border: 1px solid #ccc; border-radius: 4px;
                     background: #f7f7f7; }
    #jargon-switch .checkbox { margin: 0; }
    html, body { margin: 0; padding: 0; }
    #floating-footer {
      position: relative;
      bottom: 0;
      width: 100%;
      margin: 0;
      padding: 0;
      z-index: 1000;
    }
    .main-content { padding: 15px 30px; }
  "),
  ## Client-side toggle: flips a body class so the CSS above swaps wordings.
  tags$script(HTML(paste0(
    "$(document).on('change', '#jargon', function() {",
    "  $('body').toggleClass('jargon-on', this.checked);",
    "});"))),
  htmltools::HTML(header_content),
  div(class = "main-content",
  div(id = "jargon-switch",
      checkboxInput("jargon", "Show technical terms (jargon)", value = FALSE)),
  titlePanel(
    title = HTML(jx(
      "multiDetectR: plan how much to sample at each level of a survey",
      "multiDetectR: allocate detection effort across nested survey levels")),
    windowTitle = "multiDetectR"),
  tabsetPanel(
    id = "main_tabs",

    ## ------------------------------------------------------------------ ##
    ## Tab 0: overview                                                    ##
    ## ------------------------------------------------------------------ ##
    tabPanel(
    "Overview",
    br(),
    div(class = "about-content",
        style = "max-width: 850px; line-height: 1.6;",
      h3("What this tool does"),
      p(HTML(jx(
        paste0(
          "Many surveys sample in layers, which we call <b>levels</b>.\n",
          "For example, an environmental DNA (eDNA) survey might visit ",
          "several sites.\n",
          "It might collect several water samples at each site and run ",
          "several lab replicates on each water sample.\n",
          "Each level costs something.\n",
          "Each level also has its own chance of finding the <b>target</b>, ",
          "which is the species or substance you are looking for.\n",
          "You have one budget to spend across all of the levels.\n",
          "This tool works out how many sites, samples, and replicates to ",
          "take to get the most from that budget."),
        paste0(
          "A survey that searches for a target (for example, a species, an ",
          "infectious agent, or a contaminant) often nests its sampling.\n",
          "Sites hold water samples, and samples hold replicates.\n",
          "Each level has its own cost and its own probability of carrying ",
          "the target, and a fixed budget must be split among the levels.\n",
          "The tool implements the closed-form rule that solves this ",
          "allocation exactly for any number of levels.")))),
      h4("Who this tool is for"),
      p(HTML(paste0(
        "We designed multiDetectR for researchers, managers, and students ",
        "who plan layered surveys.\n",
        "It helps you decide how much to sample at each level.\n",
        "The best answer depends on what each level costs and how likely it ",
        "is to find the target.\n",
        "Thus, one rule of thumb cannot fit every survey, and this tool ",
        "starts from your own costs and detection chances."))),
      h4(HTML(jx("The two numbers for each level",
                 "The two numbers per level"))),
      p(HTML(jx(
        paste0(
          "Level 1 is the outermost unit, the one you report on, such as a ",
          "site.\n",
          "The innermost level might be a lab replicate.\n",
          "A <b>unit</b> is one thing you collect or test at a level, such ",
          "as one site, one water sample, or one replicate.\n",
          "For each level, you supply two numbers:"),
        paste0(
          "Levels are numbered from the outermost (reporting) level 1 to ",
          "the innermost level <i>d</i>.\n",
          "For each level <i>i</i>, you supply two numbers:")))),
      tags$ul(
        tags$li(HTML(jx(
          paste0(
            "<b>Detection chance (&theta;)</b>: the chance that one unit ",
            "finds the target, if the unit above it has the target.\n",
            "For example, it might be the chance that one water sample ",
            "catches the target when the site has it.\n",
            "If you do not know this number, see the <b>Estimate ",
            "detection chances</b> tab."),
          paste0(
            "<b>&theta;<sub><i>i</i></sub></b> (conditional detectability): ",
            "the probability that a level-<i>i</i> unit carries the target, ",
            "given that the unit containing it does.\n",
            "To estimate it from counts, see the <b>Estimating ",
            "&theta;</b> tab."))))
        ,
        tags$li(HTML(jx(
          paste0(
            "<b>Cost per unit (<i>c</i>)</b>: what adding another unit ",
            "would cost, not counting the cost of any inner units.\n",
            "For example, taking a water sample in the field might cost $40 ",
            "to collect, not counting the replicates run on it back in the ",
            "lab.\n",
            "A cost you pay once for each sample, such as extracting its ",
            "DNA, belongs to the sample.\n",
            "A cost you pay for each replicate belongs to the replicate ",
            "level."),
          paste0(
            "<b><i>c</i><sub><i>i</i></sub></b> (marginal cost): the cost ",
            "of one more level-<i>i</i> unit, excluding the cost of every ",
            "unit nested inside it.\n",
            "A cost paid once per level-<i>i</i> unit, such as one DNA ",
            "extraction per water sample, belongs in ",
            "<i>c</i><sub><i>i</i></sub>; a cost paid per inner unit belongs ",
            "to the inner level."))))
      ),
      p(HTML(jx(
        paste0(
          "With a budget, or a chance of detection you need, the tool ",
          "returns the <b>number to take (<i>n</i>)</b> at each level.\n",
          "Each number tells you how many units to take within each unit of ",
          "the level above.\n",
          "Together, the numbers are the recommended sampling design.\n",
          "For example, a design might be 20 sites, two water samples per ",
          "site, and three replicates per sample."),
        paste0(
          "Given a budget (or a required detection probability), the rule ",
          "returns <b><i>n</i><sub><i>i</i></sub></b>, the number of ",
          "level-<i>i</i> units to take within each unit of the level ",
          "above.\n",
          "The set of <i>n</i><sub><i>i</i></sub> is the recommended ",
          "sampling design.")))),
      h4(HTML(jx("Detection strength", "Detection hazard (nats)"))),
      p(HTML(jx(
        paste0(
          "The tool also reports a <b>detection strength</b> for each ",
          "level.\n",
          "Detection strength is a score for how much a unit helps you find ",
          "the target.\n",
          "It is calculated from the chance of detection, <i>P</i>, as ",
          "&minus;log(1 &minus; <i>P</i>).\n",
          "Unlike chances, strengths add up.\n",
          "For example, two units that each have a strength of 0.5 have a ",
          "strength of 1 together.\n",
          "A strength of 1 is a 63% chance of detection, a strength of 3 is ",
          "95%, and a strength of 4.6 is 99%.\n",
          "The design table shows the strength one unit gives at each level, ",
          "and the <b>cost per unit of detection strength</b>, which is ",
          "the price of one point of strength.\n",
          "A lower price is better."),
        paste0(
          "The tool also reports the detection hazard ",
          "<i>h</i><sub><i>i</i></sub> = &minus;log(1 &minus; ",
          "&theta;<sub><i>i</i></sub><i>P</i><sub><i>i</i>+1</sub>) that ",
          "one level-<i>i</i> unit delivers, in nats.\n",
          "Hazards of independent units add, so <i>n</i> units deliver ",
          "<i>n</i><sub><i>i</i></sub><i>h</i><sub><i>i</i></sub> nats, and ",
          "<i>P</i> = 1 &minus; exp(&minus;nats).\n",
          "Thus, 1 nat is 63% detection, 3.0 nats is 95%, and 4.6 nats is ",
          "99%.\n",
          "The price of a detection, &kappa;<sub><i>i</i></sub>, is the ",
          "full cost of a level-<i>i</i> unit divided by its hazard (cost ",
          "per nat).")))),
      h4("What the tool assumes"),
      tags$ul(
        tags$li(HTML(jx(
          paste0(
            "<b>The tool treats all units at a level as alike.</b>\n",
            "For example, it assumes every water sample from a site has the ",
            "same chance of detecting the target and costs the same.\n",
            "It also assumes that each result stands on its own.\n",
            "If the site has the target, every sample has the same chance ",
            "of catching it.\n",
            "If your units differ a lot, use the <i>Compare methods or ",
            "places</i> tab or run separate scenarios.\n",
            "For example, some sites might be much harder to sample than ",
            "others."),
          paste0(
            "<b>Units within a level are exchangeable.</b>\n",
            "Conditional on the unit above, units at a level are independent ",
            "Bernoulli trials with a common &theta;<sub><i>i</i></sub> and ",
            "<i>c</i><sub><i>i</i></sub>.\n",
            "Heterogeneity among units, such as differences among ",
            "locations, violates this assumption.\n",
            "The Branches tab or separate scenarios can represent that ",
            "heterogeneity.")))),
        tags$li(HTML(jx(
          paste0(
            "<b>A detection means the target was really there.</b>\n",
            "The tool does not model false positives, such as ",
            "contamination or species misidentification."),
          paste0(
            "<b>No false positives.</b>\n",
            "A detection is treated as proof of presence, so false positives ",
            "break the objective rather than degrade it.")))),
        tags$li(HTML(jx(
          paste0(
            "<b>The tool treats your numbers as known.</b>\n",
            "Fine-tuning a design to uncertain numbers can backfire ",
            "(Powell 2015).\n",
            "Thus, try a range of plausible values and check whether the ",
            "recommended design changes."),
          paste0(
            "<b>Inputs are treated as known.</b>\n",
            "Optimizing can backfire when parameters are uncertain ",
            "(Powell 2015).\n",
            "Thus, check the sensitivity of the design to plausible values ",
            "of &theta;<sub><i>i</i></sub> and <i>c</i><sub><i>i</i></sub>."))))
      ),
      h4("Uncertainty in the detection chances"),
      p(HTML(jx(
        paste0(
          "The tool treats the detection chances you enter as known, but ",
          "they are usually estimates from a pilot study or the ",
          "literature.\n",
          "The <i>Estimate detection chances</i> tab gives a rough 95% range ",
          "for each chance.\n",
          "If you send <i>All three</i> values to the <i>Single species</i> ",
          "tab, you can turn on <i>Show uncertainty</i> there.\n",
          "The other tabs do not show uncertainty.\n",
          "The tab then shows the best design for the average, the low end, ",
          "and the high end.\n",
          "Setting every level to its low end at once is more extreme than a ",
          "95% range on the result, so read these rows as a check on how ",
          "much the design depends on your numbers.\n",
          "For a fuller answer, the multiDetectR package can simulate many ",
          "plausible detection chances with <code>allocate_uncertain()</code>.\n",
          "Costs are treated as known in both approaches."),
        paste0(
          "The tool treats &theta;<sub><i>i</i></sub> as known, but in ",
          "practice it is estimated from a pilot study or the literature.\n",
          "The <i>Estimate detection chances</i> tab returns the posterior ",
          "mean and a 95% credible interval for each ",
          "&theta;<sub><i>i</i></sub>.\n",
          "Sending <i>All three</i> to the <i>Single species</i> tab and ",
          "turning on <i>Show uncertainty</i> solves the design at the ",
          "posterior mean, the lower bound, and the upper bound.\n",
          "Only that tab propagates the uncertainty.\n",
          "Setting every level to its bound at once is more extreme than a ",
          "95% interval on the result, so the rows are a sensitivity check.\n",
          "For a posterior-simulation version, use ",
          "<code>allocate_uncertain()</code> in the multiDetectR package.\n",
          "Costs are treated as known in both approaches.")))),
      h4("The key ideas"),
      tags$ul(
        tags$li(HTML(jx(
          paste0(
            "<b>Repeating cheap units is usually worth it.</b>\n",
            "Good designs put most of the repeats where they cost the ",
            "least.\n",
            "With only two levels, the exact numbers matter little.\n",
            "The more levels a survey has, the more a good design helps."),
          paste0(
            "<b>Invest in cheap inner levels.</b>\n",
            "Optimal designs usually put most replication where it is ",
            "cheapest.\n",
            "Optimizing barely matters at two levels but matters more as a ",
            "design deepens.")))),
        tags$li(HTML(jx(
          paste0(
            "<b>One number summarizes the whole survey.</b>\n",
            "At the best design, the survey boils down to one price.\n",
            "That price is the cost of one point of detection strength, a ",
            "score for how much a unit helps you find the target.\n",
            "The lower the price, the more detection each dollar buys."),
          paste0(
            "<b>One number summarizes a hierarchy.</b>\n",
            "At the optimum, the design reduces to &kappa;<sub>1</sub>, the ",
            "price of a detection at the outermost level, which sets the ",
            "budget-detection curve.")))),
        tags$li(HTML(jx(
          paste0(
            "<b>Detection strength adds up.</b>\n",
            "Chances of detection do not add, but detection strength does ",
            "(it is measured in nats).\n",
            "Thus, the tool can work out one level at a time."),
          paste0(
            "<b>Detection on a log scale.</b>\n",
            "Detection probabilities multiply, but their logs (nats) add.\n",
            "Thus, the design problem separates into one simple problem per ",
            "level, solved from the innermost level outward."))))
      ),
      h4("Using the tabs"),
      tags$ul(
        tags$li(HTML(jx(
          paste0(
            "<b>Single species.</b>\n",
            "This is the simplest case.\n",
            "Enter the number of levels, plus the detection chance and cost ",
            "per unit at each level.\n",
            "Then enter either your budget or the chance of detection you ",
            "need.\n",
            "You get the recommended design, a chart of detection against ",
            "budget, and a check of whether the design is balanced.\n",
            "You can also compare it with a design you enter, and you can ",
            "export a reproducible R script.\n",
            "If a level has a one-time setup cost, such as $500 to get a ",
            "field crew started, tick <i>Add one-time setup costs</i>.\n",
            "A setup cost at level 1 only reduces the money left for ",
            "sampling, so the answer stays exact.\n",
            "Setup costs at lower levels change the best design, so the tool ",
            "searches for it instead of using a formula."),
          paste0(
            "<b>Single species.</b>\n",
            "Set the number of levels, &theta;<sub><i>i</i></sub> and ",
            "<i>c</i><sub><i>i</i></sub> at each level, and either a fixed ",
            "budget (maximize detection) or a required detection ",
            "probability (minimize budget).\n",
            "The tool returns the per-level design, the budget-detection ",
            "frontier with the integer step function, an optimality audit, ",
            "and an optional comparison with a design you enter.\n",
            "One click exports a reproducible R script.\n",
            "Ticking <i>Add one-time setup costs</i> adds a fixed cost at ",
            "each level, paid once per unit of the level above.\n",
            "An outermost fixed cost only reduces the budget, so the exact ",
            "closed form still applies; inner fixed costs reshape the ",
            "design, so the tool uses numerical optimization.")))),
        tags$li(HTML(jx(
          paste0(
            "<b>Several targets at once (multispecies assemblage).</b>\n",
            "Use this tab when several species share one survey but differ ",
            "in how easy they are to detect.\n",
            "Enter each species' detection chance at every level, either in ",
            "the table or in a CSV file.\n",
            "Also enter a weight for how much you care about each species.\n",
            "The tool returns one design for the whole set.\n",
            "The hardest-to-find (or highest priority) species have the most ",
            "influence on that ",
            "design."),
          paste0(
            "<b>Multispecies assemblage.</b>\n",
            "Several targets share one survey but differ in ",
            "detectability.\n",
            "Enter each target's &theta;<sub><i>i</i></sub> at every level ",
            "(edit the table or upload a CSV) and a relative weight.\n",
            "The tool returns the single design that best serves the set, ",
            "which the hardest-to-detect targets govern, and a ",
            "cost-detection frontier for the assemblage.")))),
        tags$li(HTML(jx(
          paste0(
            "<b>Compare methods or places (branches).</b>\n",
            "Use this tab when your options are not interchangeable in terms of ",
            "price, efficacy, or biases.\n",
            "Examples include two methods applied to the same sample and ",
            "separate places to sample.\n",
            "For each option, enter the chance that one unit finds each ",
            "species and what one unit costs.\n",
            "The tool returns how to split the budget and whether to put it ",
            "all on one option or spread it out."),
          paste0(
            "<b>Branches (methods/places).</b>\n",
            "Use this tab when options are not nested (competing methods on ",
            "the same material, or separate places).\n",
            "Enter the per-unit detection probability of each branch for ",
            "each target and the cost of one unit.\n",
            "The tool returns the budget split and whether to concentrate on ",
            "one branch or spread effort across branches.")))),
        tags$li(HTML(jx(
          paste0(
            "<b>Estimate detection chances (rough calculator).</b>\n",
            "Use this tab when you do not know your detection chances.\n",
            "Enter counts of successes and trials for each level to get a ",
            "rough estimate and a 95% range for each chance.\n",
            "You can then send the estimates to the Single species tab.\n",
            "A second calculator estimates the replicate detection chance ",
            "from positive units only, correcting for the units with no ",
            "detection."),
          paste0(
            "<b>Estimating &theta; (rough Beta calculator).</b>\n",
            "Enter successes and trials at each level to get the posterior ",
            "mean, median, and 95% credible interval from a Beta(1, 1) ",
            "prior.\n",
            "The estimates can be sent to the Single species tab, and they ",
            "do not account for imperfect detection.\n",
            "A zero-truncated calculator estimates the per-replicate ",
            "<i>p</i> from positive parents only."))))
      ),
      p(HTML(paste0(
        "<b>Reference:</b> Lafferty KD, Larson DM, Spear SF, Schulte N, Coombs ",
        "JA, Hayer C-A, Maloy AP, Erickson RA. An exact rule ",
        "allocates detection effort across nested survey levels at any depth: ",
        "an R package and eDNA examples. <i>Methods in Ecology and Evolution</i> ",
        "(in preparation).\n",
        "See also <code>vignette(\"multiDetectR\")</code> and ",
        "<code>vignette(\"simulated-example\")</code> in the R package."))),
      p(em(paste0(
        "This software is preliminary or provisional and is subject to ",
        "revision.\n",
        "See the disclaimer in the footer.")))
    )
    ), # end Overview tab

    ## ------------------------------------------------------------------ ##
    ## Tab 1: single species                                              ##
    ## ------------------------------------------------------------------ ##
    tabPanel(
    "Single species",
    value = "Single species",
    br(),
  sidebarLayout(
    sidebarPanel(
      width = 4,
      helpText(
        HTML(jx(
          paste0(
            "Level 1 is the outermost unit, the one you report on, such as a ",
            "site.\n",
            "For each level, enter the detection chance and the cost per ",
            "unit."),
          paste0(
            "Levels run from the outermost (reporting) level 1 to the ",
            "innermost level <i>d</i>.\n",
            "For each level <i>i</i>, set the conditional detectability ",
            "&theta;<sub><i>i</i></sub> and the marginal unit cost ",
            "<i>c</i><sub><i>i</i></sub>.")))
      ),
      sliderInput("d",
                  HTML(jx("Number of levels (depth, <i>d</i>)",
                          "Number of levels (depth)")),
                  min = 1L, max = max_levels, value = 3L, step = 1L),
      checkboxInput("use_setup",
                    HTML(jx("Add one-time setup costs (fixed costs)",
                            "Add per-level fixed costs")),
                    value = FALSE),
      helpText(HTML(jx(
        paste0(
          "A setup cost is paid once for each unit of the level above, ",
          "such as $500 to get a field crew started.\n",
          "Leave this off if every cost grows with the number of units."),
        paste0(
          "A level's fixed cost is paid once per unit of the level above ",
          "it, on top of its per-unit cost.")))),
      uiOutput("level_inputs"),
      conditionalPanel(
        "input.use_setup == true",
        helpText(HTML(jx(
          paste0(
            "With setup costs below level 1, the tool can only aim to find ",
            "the target at least once, and it cannot check every design.\n",
            "The budget chart and the balance check assume no setup costs, ",
            "so they are not shown."),
          paste0(
            "With inner fixed costs only the detection goal is available, ",
            "and exhaustive search is off.\n",
            "The frontier and the optimality audit assume no fixed costs, ",
            "so they are not shown."))))),
      radioButtons("goal", HTML(jx("What counts as success?", "Goal")),
                   choiceNames = goal_choices()$names,
                   choiceValues = goal_choices()$values,
                   selected = "detection"),
      helpText(HTML(jx(
        paste0(
          "Choose the first option to find the target at least once.\n",
          "Choose the second to maximize how many samples test positive."),
        paste0(
          "The detection goal maximizes the chance of at least one ",
          "detection.\n",
          "The count goal maximizes the expected number of positive ",
          "level-1 samples.")))),
      radioButtons("constraint",
                   HTML(jx("What do you want to do?",
                           "Which optimization problem?")),
                   choiceNames = problem_choices()$names,
                   choiceValues = problem_choices()$values,
                   selected = "budget"),
      helpText(HTML(jx(
        paste0(
          "Choose one.\n",
          "You can fix your budget and get the best chance of detection.\n",
          "Or you can fix the chance of detection you need and get the ",
          "lowest cost."),
        paste0(
          "The two design problems are fixed budget (maximize detection) ",
          "and fixed detection (minimize budget).")))),
      conditionalPanel(
        "input.constraint == 'budget'",
        numericInput("budget", "Budget", value = 5000, min = 0, step = 100)
      ),
      conditionalPanel(
        "input.constraint == 'P_target'",
        numericInput("P_target",
                     HTML(jx("Chance of detection you need (<i>P</i><sup>*</sup>, 0 to 1)",
                             "Required detection probability")),
                     value = 0.95, min = 0.01, max = 0.999, step = 0.01)
      ),
      checkboxInput("integer",
                    HTML(jx("Whole numbers only (integer counts, so no half samples)",
                            "Integer replicate counts")),
                    value = TRUE),
      checkboxInput("enumerate",
                    HTML(jx("Check every possible design (exhaustive search, best for small budgets)",
                            "Use exhaustive search (small budgets)")),
                    value = FALSE),
      helpText(HTML(jx(
        paste0(
          "Checking every design is separate from the two options above.\n",
          "It finds the exact best design with whole numbers by trying every ",
          "possibility.\n",
          "It matters mainly at small budgets, where rounding can miss the ",
          "best design."),
        paste0(
          "Exhaustive search is separate from the two design problems.\n",
          "It finds the exact integer optimum by trying every design.\n",
          "It matters only at small budgets, where rounding the continuous ",
          "solution can miss the best design.")))),
      hr(),
      ## Explicit recompute: results update only when this is pressed, so a
      ## half-typed value never silently drives the outputs (F5 fix).
      checkboxInput(
        "show_uncert",
        HTML(jx("Show uncertainty (low and high estimates)",
                "Show uncertainty (lower and upper scenarios)")),
        value = FALSE),
      actionButton("calc", "Calculate", class = "btn-primary",
                   width = "100%"),
      uiOutput("stale_note"),
      hr(),
      ## Compare the optimum against a user-supplied design (Kevin's request).
      checkboxInput("compare_alt",
                    "Compare against my own design", value = FALSE),
      conditionalPanel(
        "input.compare_alt == true",
        helpText(HTML(jx(
          paste0(
            "Enter how many units you would take at each level, starting ",
            "with the outermost unit.\n",
            "The tool shows your design next to the best design.\n",
            "It reports each design's chance of detection and cost, so you ",
            "can see what your choice gives up."),
          paste0(
            "Enter your own per-level counts <i>n</i><sub>i</sub>, starting ",
            "with the outermost level.\n",
            "The tool shows the detection and cost of your design next to ",
            "the optimum, so you can see what a chosen design gives up.")))),
        uiOutput("alt_inputs")
      ),
      hr(),
      downloadButton("download_script", "Download R script")
    ),
    mainPanel(
      width = 8,
      h4("Inputs used for these results"),
      helpText(HTML(paste0(
        "The results below used these settings.\n",
        "After you change an input, press <b>Calculate</b> to refresh the ",
        "results."))),
      tableOutput("inputs_used"),
      verbatimTextOutput("headline"),
      h4("Design by level"),
      helpText(HTML(jx(
        paste0(
          "This table has one row for each level, from the outermost unit ",
          "(level 1) to the innermost.\n",
          "The first columns repeat what you entered.\n",
          "The <b>number to take</b> column is the recommended design.\n",
          "It tells you how many units to take within each unit of the ",
          "level above.\n",
          "For example, if level 2 is water samples, a 2 means two water ",
          "samples at each site.\n",
          "The last two columns describe how well each level works.\n",
          "<i>Detection strength</i> is a score for how much one unit helps ",
          "you find the target.\n",
          "The <i>cost per unit of detection strength</i> is the price of ",
          "each point of that score, and a lower price is better.\n",
          "The price at level 1 describes the whole survey and sets the chart ",
          "below."),
        paste0(
          "The table gives the optimized design, one row per level, from ",
          "the outermost level 1 to the innermost level.\n",
          "For level <i>i</i>, it shows the conditional detectability ",
          "&theta;<sub><i>i</i></sub> and the unit cost ",
          "<i>c</i><sub><i>i</i></sub> that you set, next to the allocation ",
          "the rule returns.\n",
          "The allocation includes <i>n</i><sub><i>i</i></sub>, the number of ",
          "level-<i>i</i> units to take within each unit of the level ",
          "above; <i>h</i><sub><i>i</i></sub>, the detection hazard in nats ",
          "that one such unit contributes; and &kappa;<sub><i>i</i></sub>, ",
          "the price of a detection at that level (cost per nat).\n",
          "The <i>n</i><sub><i>i</i></sub> column is the recommended ",
          "sampling design.\n",
          "&kappa;<sub>1</sub> at the outermost level summarizes the whole ",
          "hierarchy and drives the budget-detection curve below.")))),
      tableOutput("design_table"),
      uiOutput("breakdown_section"),
      uiOutput("scen_section"),
      uiOutput("unc_more"),
      h4(HTML(jx("How detection improves with budget (budget-detection frontier)",
                 "Budget-detection frontier"))),
      helpText(HTML(jx(
        paste0(
          "The smooth curve shows how the chance of detection rises with ",
          "budget if you could take any amount of each unit.\n",
          "The grey steps show what you can do with whole numbers only.\n",
          "Detection stays flat until the budget covers one more whole unit ",
          "at level 1.\n",
          "Hover over the chart to read the budget and the chance of ",
          "detection at the cursor."),
        paste0(
          "The smooth curve is the continuous frontier, ",
          "<i>P</i>(<i>B</i>) = 1 &minus; exp(&minus;<i>B</i> / ",
          "&kappa;<sub>1</sub>).\n",
          "With integer replicate counts, the achievable detection is a ",
          "step function (grey).\n",
          "It rises only when the budget crosses the cost of the next whole ",
          "outermost unit, so extra budget between steps buys nothing.\n",
          "Hover to read the budget and detection at the cursor.")))),
      plotOutput("frontier", height = "340px",
                 hover = hoverOpts(id = "frontier_hover", delay = 50,
                                   delayType = "throttle")),
      verbatimTextOutput("frontier_readout"),
      conditionalPanel(
        "input.compare_alt == true",
        h4(HTML(jx("Your design vs the best design",
                   "Your design vs the optimum"))),
        helpText(HTML(jx(
          paste0(
            "This table compares your design with the best design at the ",
            "same settings.\n",
            "It shows each design's chance of detection and cost."),
          paste0(
            "This table compares your design with the optimum at the same ",
            "settings.\n",
            "It shows the detection each design reaches and its cost.")))),
        tableOutput("compare_table")
      ),
      h4(HTML(jx("Is the design balanced? (optimality audit)",
                 "Optimality audit (A = B at the optimum)"))),
      helpText(HTML(jx(
        paste0(
          "This check shows whether any level has too many or too few ",
          "repeats.\n",
          "Columns A and B should be close to each other.\n",
          "A is the share of a level's detection power that comes from the ",
          "units inside it.\n",
          "B is the share of its spending that goes to those units.\n",
          "A big gap means that level needs more or fewer repeats.\n",
          "Small gaps are normal when you use whole numbers."),
        paste0(
          "At an optimal design, each level spends the same share of its ",
          "budget on the units nested inside it (B) as those units ",
          "contribute to the level's detection power (A).\n",
          "The table reports A and B for every level that contains another ",
          "level.\n",
          "At the continuous optimum, A &minus; B is zero (up to rounding ",
          "for integer counts), so a large gap flags a level that is over- ",
          "or under-replicated.")))),
      tableOutput("identity_table")
    )
  )
  ), # end Tab 1


    ## ------------------------------------------------------------------ ##
    ## Tab 2: multispecies assemblage                                     ##
    ## ------------------------------------------------------------------ ##
    tabPanel(
    HTML(jx("Several targets at once (multispecies assemblage)",
            "Multispecies assemblage")),
    value = "Multispecies assemblage",
    br(),
    sidebarLayout(
      sidebarPanel(
        width = 4,
        helpText(HTML(jx(
          paste0(
            "Use this tab when several targets (for example, species) share ",
            "one survey but differ in how easy they are to detect.\n",
            "Enter each target's detection chance at every level, plus a ",
            "<i>weight</i> for how much you care about that target (equal by ",
            "default).\n",
            "The tool returns one design for the whole set.\n",
            "The hardest-to-find (or highest priority) targets have the most ",
            "influence on that ",
            "design."),
          paste0(
            "Several targets (for example, species) share one survey but ",
            "differ in detectability.\n",
            "Enter each target's conditional detectability ",
            "&theta;<sub><i>i</i></sub> at every level in the table, plus a ",
            "relative <i>weight</i> (equal by default).\n",
            "The rule returns the single design that best serves the whole ",
            "set, and the hardest-to-detect targets govern it.")))),
        sliderInput("m_d",
                    HTML(jx("Number of levels (depth, <i>d</i>)",
                            "Number of levels (depth)")),
                    min = 1L, max = max_levels, value = 3L, step = 1L),
        sliderInput("m_targets",
                    HTML(jx("Number of species (targets)",
                            "Number of targets")),
                    min = 1L, max = max_targets, value = 2L, step = 1L),
        helpText(HTML(jx(
          paste0(
            "Double-click a cell to edit the detection-chance table.\n",
            "All targets share the cost per unit at each level, which you ",
            "set in the cost row."),
          paste0(
            "Edit the &theta; table by double-clicking a cell.\n",
            "The per-level unit costs <i>c</i><sub><i>i</i></sub> are ",
            "shared across targets and set in the cost row.")))),
        numericInput("m_budget", "Budget", value = 5000, min = 0, step = 100),
        checkboxInput("m_integer",
                      HTML(jx("Whole numbers only (integer counts, so no half samples)",
                              "Integer replicate counts")),
                      value = TRUE),
        hr(),
        ## Explicit recompute (F5 fix): edits to the tables below commit only on
        ## click-out, so results update on this button, not mid-edit.
        actionButton("m_calc", "Calculate", class = "btn-primary",
                     width = "100%"),
        uiOutput("m_stale_note"),
        hr(),
        helpText(HTML(paste0(
          "Alternatively, upload a CSV with the columns <code>target, ",
          "theta_1, ..., theta_d, weight</code>.\n",
          "Here, theta_1 is the detection chance at level 1, theta_2 is the ",
          "detection chance at level 2, and so on.\n",
          "Uploading replaces the table."))),
        fileInput("m_csv", NULL, accept = ".csv"),
        downloadButton("m_template", "Download CSV template"),
        tags$br(), tags$br(),
        downloadButton("m_download_script", "Download R script")
      ),
      mainPanel(
        width = 8,
        h4(HTML(jx("Detection chance (&theta;) for each target (editable)",
                   "Per-target detectabilities (editable)"))),
        DT::DTOutput("m_theta_table"),
        tags$br(),
        h4(HTML(jx("Cost per unit (<i>c</i>) at each level (shared)",
                   "Shared per-level unit costs"))),
        DT::DTOutput("m_cost_table"),
        tags$br(),
        h4("Inputs used for these results"),
        helpText(HTML(paste0(
          "The results below used these values.\n",
          "After you edit the tables or the budget, press <b>Calculate</b> ",
          "to refresh the results."))),
        tableOutput("m_inputs_used"),
        verbatimTextOutput("m_headline"),
        h4(HTML(jx("One design for all targets (shared assemblage design)",
                   "Shared assemblage design"))),
        helpText(HTML(jx(
          paste0(
            "This table shows the one design that serves all targets, one ",
            "row per level.\n",
            "It gives the number of units to take at each level, within each ",
            "unit of the level above."),
          paste0(
            "This table shows the single design that serves all targets, ",
            "one row per level.\n",
            "<i>n</i><sub><i>i</i></sub> is the number of level-<i>i</i> ",
            "units to take within each unit above.")))),
        tableOutput("m_design_table"),
        h4("Detection by target"),
        helpText(HTML(jx(
          paste0(
            "This table shows each target's chance of detection under the ",
            "shared design and its <b>miss weight</b>.\n",
            "The miss weight is how much you care about the target times the ",
            "chance that the survey misses it.\n",
            "The target with the largest miss weight (marked) has the most ",
            "influence on the design.\n",
            "Thus, effort moves toward hard-to-find targets, not the average ",
            "target."),
          paste0(
            "The table shows each target's detection probability under the ",
            "shared design, with its miss weight &lambda; = weight &times; ",
            "(1 &minus; detection).\n",
            "The target with the largest &lambda; (marked) binds the ",
            "design.\n",
            "Thus, effort moves toward the elusive targets, not the average ",
            "target.")))),
        tableOutput("m_target_table"),
        h4(HTML(jx("How detection improves with budget (cost-detection frontier, all targets)",
                   "Assemblage cost-detection frontier (Pareto analogue)"))),
        helpText(HTML(jx(
          paste0(
            "This chart shows the overall (weighted) chance of detection as ",
            "the budget grows.\n",
            "The tool finds the best shared design again at each budget.\n",
            "The marked point is your current budget.\n",
            "Detection rises steeply at first and then levels off, because ",
            "the hardest-to-find (or highest priority) targets set the limit."),
          paste0(
            "The chart shows the weighted detection <i>D</i> that the ",
            "assemblage reaches as the budget grows, with the shared design ",
            "re-optimized at each budget.\n",
            "It is the multispecies analogue of the single-species frontier ",
            "and of the cost-richness Pareto front, with <i>D</i> in the ",
            "role of richness.\n",
            "The marked point is the current budget.\n",
            "Detection climbs steeply at first and then flattens as the ",
            "elusive targets become the binding constraint.")))),
        plotOutput("m_frontier", height = "320px")
      )
    )
    ), # end Tab 2

    ## ------------------------------------------------------------------ ##
    ## Tab 3: branches (complementary methods or places)                  ##
    ## ------------------------------------------------------------------ ##
    tabPanel(
    HTML(jx("Compare methods or places (branches)",
            "Branches (methods/places)")),
    value = "Branches (methods/places)",
    br(),
    sidebarLayout(
      sidebarPanel(
        width = 4,
        helpText(HTML(jx(
          paste0(
            "Use this tab when your options are <b>not</b> interchangeable ",
            "in terms of price, efficacy, or biases.\n",
            "Examples include two methods applied to the same material and ",
            "separate places to sample.\n",
            "The tool returns how to split a budget across the options to ",
            "give the best chance of detecting the targets.\n",
            "It also tells you whether to put the whole budget on one option ",
            "or spread it out."),
          paste0(
            "Branches are options that are not nested within one another: ",
            "separate methods applied to the same material, or separate ",
            "places to sample.\n",
            "The tool returns the budget split that maximizes the chance of ",
            "detecting the targets, and whether to concentrate on one branch ",
            "or spread across branches (manuscript Supplement S1.5).")))),
        helpText(HTML(paste0(
          "Describe each option in everyday terms.\n",
          "Enter the chance that <b>one unit</b> of effort (one sample or ",
          "one lab test) detects each target, and what one unit ",
          "<b>costs</b>.\n",
          "The tool converts these numbers to detection rates."))),
        sliderInput("b_targets",
                    HTML(jx("Number of species (targets)",
                            "Number of targets")),
                    min = 1L, max = max_targets, value = 1L, step = 1L),
        sliderInput("b_branches",
                    HTML(jx("Number of options (branches: methods or places)",
                            "Number of branches (methods/places)")),
                    min = 2L, max = 8L, value = 2L, step = 1L),
        numericInput("b_budget", "Total budget ($)",
                     value = 1000, min = 0, step = 50),
        hr(),
        ## Explicit recompute (F5 fix): table edits commit on click-out, so
        ## results update on this button rather than mid-edit.
        actionButton("b_calc", "Calculate", class = "btn-primary",
                     width = "100%"),
        uiOutput("b_stale_note"),
        hr(),
        downloadButton("b_download_script", "Download R script")
      ),
      mainPanel(
        width = 8,
        h4(HTML(jx("Chance that one unit detects each target (editable)",
                   "Per-unit detection probability (editable)"))),
        helpText(HTML(paste0(
          "Rows are targets, and columns are options (branches).\n",
          "Each cell is the chance that one unit of that option detects ",
          "that target, from 0 up to (but not including) 1.\n",
          "A value of 0 means the option cannot detect the target, such as a ",
          "place where the target is absent.\n",
          "A value of 1 is not allowed, because a sure detection from one ",
          "unit would mean an infinite detection rate."))),
        DT::DTOutput("b_prob_table"),
        tags$br(),
        h4(HTML(jx("Cost of one unit of each option ($)",
                   "Cost of one unit of each branch ($)"))),
        helpText("The cost of one sample or one lab test from each option."),
        DT::DTOutput("b_cost_table"),
        tags$br(),
        h4("Inputs used for these results"),
        helpText(HTML(paste0(
          "The results below used these values.\n",
          "After you edit the tables or the budget, press <b>Calculate</b> ",
          "to refresh the results."))),
        tableOutput("b_inputs_used"),
        verbatimTextOutput("b_headline"),
        h4(HTML(jx("Best budget split", "Optimal budget split"))),
        tableOutput("b_share_table"),
        plotOutput("b_share_plot", height = "260px")
      )
    )
    ), # end Tab 3

    ## ------------------------------------------------------------------ ##
    ## Tab 4: estimate detection chances (rough Beta calculator)           ##
    ## ------------------------------------------------------------------ ##
    tabPanel(
    HTML(jx("Estimate detection chances (rough calculator)",
            "Estimating &theta; (rough Beta calculator)")),
    value = "Estimate detection chances",
    br(),
    h3(HTML(jx("Estimate your detection chances",
               "Estimating detection probabilities (&theta;)"))),
    p(HTML(jx(
      paste0(
        "The other tabs need a detection chance for every level.\n",
        "This tab helps you get a rough estimate of each one from simple ",
        "counts.\n",
        "Designs are often robust to small errors in these chances, and ",
        "<i>Show uncertainty</i> on the Single species tab shows how much ",
        "your design depends on them."),
      paste0(
        "The other tabs need a conditional detectability ",
        "&theta;<sub><i>i</i></sub> at every level.\n",
        "This tab gives a rough estimate of each one from counts of ",
        "successes and trials.\n",
        "Optimal designs are often robust to small errors in &theta;, and ",
        "<i>Show uncertainty</i> on the Single species tab shows how ",
        "sensitive a design is to them.")))),
    tabsetPanel(
      id = "est_tabs",

      ## ---- inner tab 1: overview ----------------------------------------
      tabPanel(
        "Overview",
        br(),
        div(class = "about-content",
            style = "max-width: 850px; line-height: 1.6;",
          h4(HTML(jx("A rough calculation",
                     "A back-of-the-envelope calculation"))),
          p(HTML(jx(
            paste0(
              "This tab gives back-of-the-envelope estimates.\n",
              "They are quick and easy, but they do not account for ",
              "imperfect detection.\n",
              "Thus, use them to get a sense of scale, not as final ",
              "answers."),
            paste0(
              "This tab gives back-of-the-envelope estimates from a Beta ",
              "distribution.\n",
              "The estimates do not account for imperfect detection.\n",
              "Thus, they can be biased, and they are best for getting a ",
              "sense of scale.")))),
          h4(HTML(jx("A more careful method: occupancy models",
                     "A more careful method: occupancy models"))),
          p(HTML(jx(
            paste0(
              "An <b>occupancy model</b> is a more careful way to estimate ",
              "detection chances.\n",
              "It uses repeated samples to account for the chance that a ",
              "target is present but missed, at every level.\n",
              "For eDNA surveys, see MacKenzie et al. (2017), Nichols et ",
              "al. (2008), Dorazio and Erickson (2018), and Erickson and ",
              "Peterman (2021).\n",
              "If you can fit an occupancy model, use its estimates instead ",
              "of the ones from this tab."),
            paste0(
              "Occupancy models are one method for estimating detection ",
              "probabilities at several nested levels while accounting for ",
              "imperfect detection.\n",
              "For eDNA surveys, see MacKenzie et al. (2017), Nichols et ",
              "al. (2008), Dorazio and Erickson (2018), and Erickson and ",
              "Peterman (2021).\n",
              "If you can fit one, use its posterior estimates of ",
              "&theta;<sub><i>i</i></sub> instead.")))),
          h4("You need data"),
          p(HTML(paste0(
            "Every estimate comes from data.\n",
            "Run a <b>pilot study</b>, which is a small, early survey that ",
            "tests your methods, or take counts from the literature, such ",
            "as a published eDNA survey of a similar species and system.\n",
            "If you have neither, try a range of plausible detection ",
            "chances on the other tabs and check whether the recommended ",
            "design changes."))),
          h4("How the calculator works"),
          p(HTML(jx(
            paste0(
              "For each level, you enter the number of <b>successes</b> and ",
              "the number of <b>trials</b>.\n",
              "A trial is one unit you checked, and a success is a unit ",
              "where the target was found.\n",
              "The calculator describes the unknown detection chance with a ",
              "Beta distribution, a standard way to describe a chance ",
              "between 0 and 1.\n",
              "It starts from a flat prior, Beta(1, 1), which treats every ",
              "chance as equally likely before you add data.\n",
              "Your counts then update this prior.\n",
              "The calculator reports the average (mean), the middle value ",
              "(median), and a <b>95% credible interval</b>.\n",
              "The credible interval is the range that has a 95% probability ",
              "of containing the true detection chance, given your counts ",
              "and the flat prior.\n",
              "More trials narrow the interval, so larger samples tighten ",
              "the estimate.\n",
              "You can also enter counts from the literature, and decimals ",
              "are allowed.\n",
              "For example, a published detection chance of 0.4 from about ",
              "ten trials is four successes in ten trials."),
            paste0(
              "For each level, the posterior for ",
              "&theta;<sub><i>i</i></sub> given <i>x</i> successes in ",
              "<i>n</i> trials and a Beta(1, 1) prior is Beta(1 + ",
              "<i>x</i>, 1 + <i>n</i> &minus; <i>x</i>).\n",
              "The calculator reports the posterior mean, the posterior ",
              "median, and the 95% equal-tailed credible interval from the ",
              "2.5% and 97.5% quantiles (<code>qbeta()</code> in R).\n",
              "The interval narrows as the number of trials grows.\n",
              "Counts can be non-integers, for example expected counts from ",
              "the literature.")))),
          h4("How to get your data"),
          p(HTML(paste0(
            "Count the units level by level, starting with level 1.\n",
            "At each level, count the units you checked (trials) and the ",
            "units where the target was found (successes).\n",
            "Then move to the next level, and count only inside the units ",
            "that were successes at the level above."))),
          p(tags$b("Worked example: a lake")),
          tags$ul(
            tags$li(HTML(paste0(
              "<b>Level 1 (sites).</b>\n",
              "You sampled ten sites on the lake, and the species was found ",
              "at three.\n",
              "That is three successes in ten trials."))),
            tags$li(HTML(paste0(
              "<b>Level 2 (water bottles).</b>\n",
              "You collected five bottles at each of the three positive ",
              "sites, for 15 bottles.\n",
              "At each site, two bottles tested positive, for six positive ",
              "bottles.\n",
              "The example uses one site: two successes in five trials."))),
            tags$li(HTML(paste0(
              "<b>Level 3 (lab replicates).</b>\n",
              "You ran six lab replicates on each of the six positive ",
              "bottles.\n",
              "The example uses one bottle, and three of its six replicates ",
              "were positive.\n",
              "That is three successes in six trials.")))
          ),
          p(HTML(paste0(
            "<b>One unit or all of them?</b>\n",
            "At levels 2 and 3, you could instead pool the counts from every ",
            "positive unit at the level above: six successes in 15 trials ",
            "for bottles, and 18 successes in 36 trials for replicates, if ",
            "each bottle had three positive replicates.\n",
            "Pooling gives about the same average but a narrower 95% ",
            "range, because it uses more trials.\n",
            "That narrower range is right only if the units at the level ",
            "above are alike.\n",
            "If some sites hold more eDNA than others, bottles from the same ",
            "site are not independent, and the pooled range is too narrow.\n",
            "Using one unit gives a wider range, which is the safer choice ",
            "when you are not sure, but it leaves out data.\n",
            "To check, compare the counts unit by unit: similar counts, such ",
            "as two of five at every site, support pooling, and very ",
            "different counts do not.\n",
            "A multi-level model, such as an occupancy model, accounts for ",
            "this nesting and for imperfect detection more robustly than ",
            "either choice."))),
          tableOutput("est_example"),
          p(HTML(paste0(
            "To try these numbers, press <i>Load the lake example</i> on ",
            "the Calculator tab."))),
          p(HTML(paste0(
            "These counts leave out imperfect detection.\n",
            "For example, the seven sites with no detection may still hold ",
            "the species, which makes the site estimate too low.\n",
            "Also, the replicate estimate counts only bottles that tested ",
            "positive, which makes it too high.\n",
            "An occupancy model corrects for both problems.\n",
            "The <i>Replicate calculator</i> tab corrects the second one for ",
            "the innermost level."))),
          p(tags$b("References")),
          p(HTML(paste0(
            "Dorazio RM, Erickson RA (2018) ednaoccupancy: an R package ",
            "for multiscale occupancy modelling of environmental DNA ",
            "data. <i>Molecular Ecology Resources</i> 18:368-380."))),
          p(HTML(paste0(
            "Erickson RA, Peterman LL (2021) occStan: occupancy models ",
            "with RStan, version 1.0. U.S. Geological Survey software ",
            "release."))),
          p(HTML(paste0(
            "MacKenzie DI, Nichols JD, Royle JA, Pollock KH, Bailey L, ",
            "Hines JE (2017) <i>Occupancy Estimation and Modeling</i>, ",
            "2nd edition. Elsevier."))),
          p(HTML(paste0(
            "Nichols JD, Bailey LL, O'Connell AF Jr, Talancy NW, ",
            "Campbell Grant EH, Gilbert AT, Annand EM, Husband TP, ",
            "Hines JE (2008) Multi-scale occupancy estimation and ",
            "modelling using multiple detection methods. <i>Journal of ",
            "Applied Ecology</i> 45:1321-1329.")))
        )
      ),

      ## ---- inner tab 2: calculator --------------------------------------
      tabPanel(
        "Calculator",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            helpText(HTML(jx(
              paste0(
                "Enter the number of successes and the number of trials for ",
                "each level.\n",
                "A trial is one unit you checked, and a success is a unit ",
                "where the target was found.\n",
                "Count only inside the units that were successes at the ",
                "level above (see the Overview)."),
              paste0(
                "Enter the successes <i>x</i> and trials <i>n</i> at each ",
                "level.\n",
                "Count only inside the units that were successes at the ",
                "level above (see the Overview).")))),
            sliderInput("e_d",
                        HTML(jx("Number of levels (depth, <i>d</i>)",
                                "Number of levels (depth)")),
                        min = 1L, max = max_levels, value = 3L, step = 1L),
            helpText(HTML(paste0(
              "Double-click a cell in the table to edit it.\n",
              "Decimals are allowed, for example for expected counts from ",
              "the literature."))),
            actionButton("e_example", "Load the lake example",
                         class = "btn-default", width = "100%"),
            tags$br(), tags$br(),
            actionButton("e_calc", "Calculate", class = "btn-primary",
                         width = "100%"),
            uiOutput("e_stale_note"),
            hr(),
            h5(HTML(jx("Send these detection chances to the Single species tab",
                       "Send the estimates to the Single species tab"))),
            helpText(HTML(jx(
              paste0(
                "Press Calculate first.\n",
                "This replaces the detection chances on the Single species ",
                "tab.\n",
                "It does not change costs or budgets.\n",
                "If you choose <i>All three</i>, that tab shows the best ",
                "design for the average, the low end, and the high end.\n",
                "The Several targets tab cannot use these estimates, because ",
                "it needs detection chances for each species and does not ",
                "show uncertainty, so enter its values there."),
              paste0(
                "Press Calculate first.\n",
                "This replaces &theta;<sub><i>i</i></sub> on the Single ",
                "species tab, and it does not change costs or budgets.\n",
                "If you choose <i>All three</i>, that tab solves the design ",
                "at the posterior mean, the lower bound, and the upper ",
                "bound.\n",
                "The multispecies tab takes per-target &theta; and does not ",
                "propagate uncertainty, so it is not filled from here.")))),
            radioButtons(
              "e_fill_stat",
              HTML(jx("Which value should it send?",
                      "Which summary should it send?")),
              choiceNames = list(
                HTML(jx("Average (mean)", "Posterior mean")),
                HTML(jx("Middle value (median)", "Posterior median")),
                HTML(jx("Low end of the 95% range", "Lower 95% bound")),
                HTML(jx("High end of the 95% range", "Upper 95% bound")),
                HTML(jx("All three (average, low end, and high end)",
                        "All three (mean, lower, and upper)"))),
              choiceValues = c("mean", "median", "lower", "upper", "all"),
              selected = "mean"),
            actionButton("e_fill", "Fill the Single species tab",
                         width = "100%"),
            hr(),
            downloadButton("e_download_script", "Download R script")
          ),
          mainPanel(
            width = 8,
            h4("Your counts (editable)"),
            DT::DTOutput("e_table"),
            tags$br(),
            h4("Results"),
            helpText(HTML(paste0(
              "The results below used the counts you had when you last ",
              "pressed <b>Calculate</b>.\n",
              "After you change a count, press <b>Calculate</b> to refresh ",
              "the results."))),
            tableOutput("e_results"),
            h4(HTML(jx("The distribution of each detection chance",
                       "Posterior distribution of each &theta;"))),
            helpText(HTML(jx(
              paste0(
                "Each curve shows how likely each detection chance is, ",
                "given your counts.\n",
                "The shaded area is the 95% credible interval, and the ",
                "dashed line is the average.\n",
                "A narrow curve means your counts pin the chance down ",
                "well.\n",
                "A wide curve means you need more trials."),
              paste0(
                "Each panel shows the posterior density of ",
                "&theta;<sub><i>i</i></sub>.\n",
                "The shaded region is the 95% credible interval, and the ",
                "dashed line is the posterior mean.\n",
                "A wide density means the counts carry little information, ",
                "so more trials are needed.")))),
            plotOutput("e_plot", height = "auto")
          )
        )
      ),

      ## ---- inner tab 3: zero-truncated calculator (Kevin, 2026-12-02) ----
      tabPanel(
        HTML(jx("Replicate calculator (zero-truncated)",
                "Zero-truncated estimate of <i>p</i>")),
        value = "Zero-truncated calculator",
        br(),
        sidebarLayout(
          sidebarPanel(
            width = 4,
            helpText(HTML(jx(
              paste0(
                "Use this calculator when you have replicate counts from ",
                "units where the target was found, for example positive ",
                "water samples and their lab replicates.\n",
                "Enter one row for each positive unit: the replicates that ",
                "detected the target (successes) and the replicates you ran ",
                "(trials).\n",
                "Leave out units with no detection.\n",
                "A unit with no detection cannot tell you whether the target ",
                "was absent or every replicate missed it, and the calculator ",
                "corrects for leaving those units out.\n",
                "Thus, it gives a better estimate of the replicate detection ",
                "chance than dividing successes by trials, which is too high ",
                "when only positive units are counted.\n",
                "Use at least five positive units."),
              paste0(
                "This is a zero-truncated binomial estimate of the ",
                "per-replicate detection probability <i>p</i>.\n",
                "Enter, for each parent unit with at least one detection, ",
                "the positive replicates <i>k</i> and the replicates run ",
                "<i>n</i>; trials may differ among parents.\n",
                "Parents with no detection are omitted, and the truncation ",
                "term &minus;log(1 &minus; (1 &minus; <i>p</i>)<sup><i>n</i>",
                "</sup>) accounts for them.\n",
                "The estimate maximizes the one-parameter likelihood, and the ",
                "interval is the 95% profile-likelihood interval.\n",
                "It shrinks toward the naive <i>k</i>/<i>n</i> as <i>n</i> ",
                "grows.\n",
                "At least five positive parents are recommended.")))),
            sliderInput("z_n",
                        HTML(jx("Number of positive units",
                                "Number of positive parents")),
                        min = 1L, max = 30L, value = 6L, step = 1L),
            helpText(HTML(paste0(
              "Double-click a cell in the table to edit it.\n",
              "Counts must be whole numbers, and each positive unit needs at ",
              "least one success."))),
            actionButton("z_example", "Load the example",
                         class = "btn-default", width = "100%"),
            tags$br(), tags$br(),
            actionButton("z_calc", "Calculate", class = "btn-primary",
                         width = "100%"),
            uiOutput("z_stale_note"),
            hr(),
            h5(HTML(jx("Send this estimate to the Single species tab",
                       "Send the estimate to the Single species tab"))),
            numericInput("z_level",
                         HTML(jx("Level it estimates (usually the innermost)",
                                 "Level <i>i</i> it estimates")),
                         value = 3, min = 1, max = max_levels, step = 1),
            helpText(HTML(jx(
              paste0(
                "This replaces the detection chance at that one level only.\n",
                "Other levels, costs, and budgets stay as they are, and the ",
                "Single species tab must already have at least that many ",
                "levels."),
              paste0(
                "This replaces &theta;<sub><i>i</i></sub> at that level ",
                "only; the other inputs are unchanged.")))),
            actionButton("z_fill", "Fill the Single species tab",
                         width = "100%")
          ),
          mainPanel(
            width = 8,
            h4("Positive units (editable)"),
            DT::DTOutput("z_table"),
            tags$br(),
            h4("Results"),
            helpText(HTML(paste0(
              "The results below used the counts you had when you last ",
              "pressed <b>Calculate</b>."))),
            tableOutput("z_results"),
            uiOutput("z_notes")
          )
        )
      )
    )
    )
    # end Tab 4

  ) # end tabsetPanel
  ), # end main-content div
  div(id = "floating-footer",
    htmltools::HTML(footer_content)
  )
)

server <- function(input, output, session) {

  ## Server-side jargon switch, for text built in R (headlines, plot labels).
  ## Labels, table headers, and help text in the UI use jx() and switch in the
  ## browser instead.
  jg <- function(plain, tech) if (isTRUE(input$jargon)) tech else plain

  ## Detection chances sent from the "Estimate detection chances" tab.
  ## The dynamic level inputs on the Single species tab read this when they
  ## render, and an observer near the end of the server fills inputs that
  ## already exist.
  fill_queue <- reactiveVal(NULL)
  prefill_theta <- function(tab, d) {
    q <- isolate(fill_queue())
    if (!is.null(q) && tab %in% q$tabs && length(q$theta) == d) {
      q$theta
    } else {
      rep(0.5, d)
    }
  }

  ## Mean, lower, and upper detection chances sent with "All three" (a 3 x d
  ## matrix), shown as three scenarios on the Single species tab.
  fill_scen <- reactiveVal(NULL)
  ## Posterior draws of theta (2,000 x d) sent with "All three", used for the
  ## chance that a design reaches a target.
  fill_draws <- reactiveVal(NULL)

  ## Dynamically generated per-level theta and cost inputs. Each level gets a
  ## heading that names where it sits in the hierarchy (level 1 = outermost /
  ## reporting, level d = innermost), so a user always knows which end is which.
  output$level_inputs <- renderUI({
    d <- input$d
    setup <- isTRUE(input$use_setup)
    ## Keep what the user already typed when the depth or the setup-cost
    ## switch changes; otherwise use the defaults.
    keep <- function(prefix, default) {
      vapply(seq_len(d), function(i) {
        v <- isolate(input[[paste0(prefix, i)]])
        if (is.null(v) || length(v) != 1L || is.na(v)) default[i]
        else as.numeric(v)
      }, numeric(1))
    }
    defaults_theta <- keep("theta_", prefill_theta("main", d))
    defaults_cost <- keep("cost_", default_costs(d))   # outer levels cost more
    defaults_fixed <- keep("fixed_", rep(0, d))
    wd <- if (setup) 4 else 6
    lapply(seq_len(d), function(i) {
      cols <- list(
        column(wd, numericInput(
          paste0("theta_", i),
          HTML(lab_theta(i)),
          value = defaults_theta[i], min = 0.001, max = 0.999, step = 0.01)),
        column(wd, numericInput(
          paste0("cost_", i),
          HTML(lab_cost(i)),
          value = defaults_cost[i], min = 0.0001, step = 1)))
      if (setup) {
        cols[[3]] <- column(wd, numericInput(
          paste0("fixed_", i),
          HTML(jx(sprintf("Setup cost (fixed<sub>%d</sub>)", i),
                  sprintf("fixed<sub>%d</sub>", i))),
          value = defaults_fixed[i], min = 0, step = 10))
      }
      ## Bottom-align the boxes, so a label that wraps to more lines does not
      ## push its box below the others.
      cols$style <- "display:flex; flex-wrap:wrap; align-items:flex-end;"
      tagList(
        tags$p(tags$b(level_label(i, d)),
               style = "margin-bottom:2px; margin-top:8px;"),
        do.call(fluidRow, cols)
      )
    })
  })

  ## Collect the per-level vectors from the dynamic inputs. The per-level
  ## numericInputs are generated by renderUI, so on first load (and briefly after
  ## the depth slider changes) some do not exist yet and read as NULL. Pull each
  ## with a NA fallback so this never errors on a length-0 NULL; callers gate on
  ## the NAs via req()/validate().
  inputs <- reactive({
    d <- input$d
    pull <- function(prefix) {
      vapply(seq_len(d), function(i) {
        v <- input[[paste0(prefix, i)]]
        if (is.null(v) || length(v) != 1L) NA_real_ else as.numeric(v)
      }, numeric(1))
    }
    list(theta = pull("theta_"), cost = pull("cost_"),
         fixed = if (isTRUE(input$use_setup)) pull("fixed_") else rep(0, d))
  })

  ## TRUE when the computed design carries any one-time setup cost.
  has_setup <- reactive(any(snap()$fixed > 0))

  ## Snapshot of the inputs that the current results were computed from. This is
  ## taken only when Calculate is pressed (and once on load), so every output and
  ## the "inputs used" table read ONE frozen copy -- a half-typed value can never
  ## drive the results, and the user can see exactly what was computed (F5 fix).
  snap <- eventReactive(input$calc, {
    iv <- inputs()
    ## Wait for the renderUI level inputs to exist before taking the first
    ## snapshot, so the initial (pre-render) all-NA read does not become the
    ## computed result.
    req(length(iv$theta) == input$d,
        !any(is.na(iv$theta)), !any(is.na(iv$cost)), !any(is.na(iv$fixed)))
    list(theta = iv$theta, cost = iv$cost, fixed = iv$fixed, d = input$d,
         goal = input$goal,
         constraint = input$constraint, budget = input$budget,
         P_target = input$P_target, integer = input$integer,
         enumerate = input$enumerate)
  }, ignoreNULL = FALSE)

  ## Run the allocation on the frozen snapshot, guarding against transient NULL
  ## inputs and bad values.
  design <- reactive({
    s <- snap()
    req(length(s$theta) == s$d, !any(is.na(s$theta)), !any(is.na(s$cost)))
    validate(
      need(all(s$theta > 0 & s$theta < 1),
           "Each detection chance (theta) must be between 0 and 1."),
      need(all(s$cost > 0), "Each cost must be positive."),
      need(all(s$fixed >= 0), "Each setup cost must be zero or positive.")
    )
    setup <- any(s$fixed > 0)
    args <- list(theta = s$theta, cost = s$cost, goal = s$goal,
                 integer = s$integer)
    if (s$constraint == "budget") {
      validate(need(!is.na(s$budget) && s$budget > 0,
                    "Budget must be positive."))
      args$budget <- s$budget
    } else {
      if (s$goal == "count") {
        validate(need(FALSE, paste0(
          "A required detection probability applies only to the detection ",
          "goal. Switch the goal, or use a budget.")))
      }
      args$P_target <- s$P_target
    }
    if (setup) {
      validate(
        need(!(s$goal == "count" && any(s$fixed[-1] > 0)), paste0(
          "With setup costs below level 1, only the goal of finding the ",
          "target at least once is available. Switch the goal, or set those ",
          "setup costs to 0.")),
        need(!isTRUE(s$enumerate), paste0(
          "Checking every design is not available with setup costs. Untick ",
          "it, or set the setup costs to 0.")))
      args$fixed <- s$fixed
    }

    tryCatch({
      if (setup) {
        do.call(allocate_fixed_cost, args)
      } else if (isTRUE(s$enumerate) && s$constraint == "budget") {
        do.call(enumerate_designs,
                args[c("theta", "cost", "budget", "goal")])
      } else {
        do.call(allocate, args)
      }
    }, error = function(e) {
      validate(need(FALSE, solve_error_text(e)))
    })
  })

  ## Table of the inputs the current results were computed from (the snapshot).
  output$inputs_used <- renderTable({
    s <- snap()
    req(length(s$theta) == s$d)
    constraint_txt <- if (s$constraint == "budget")
      sprintf(jx("Budget = %.4g", "Fixed budget = %.4g"), s$budget, s$budget)
    else
      sprintf(jx("Chance of detection needed = %.4g", "Required detection = %.4g"),
              s$P_target, s$P_target)
    data.frame(
      "Setting" = c(jx("Number of levels (depth)", "Levels (depth)"),
                    jx("Success measured as", "Goal"),
                    jx("What you asked for (optimization problem)", "Optimization problem"),
                    jx("Whole numbers only (integer counts)", "Integer counts"),
                    jx("Checked every design (exhaustive search)", "Exhaustive search"),
                    jx("Detection chance (&theta;) per level, outermost to innermost",
                       "&theta; per level (outer&rarr;inner)"),
                    jx("Cost per unit (<i>c</i>) per level, outermost to innermost",
                       "<i>c</i> per level (outer&rarr;inner)"),
                    jx("One-time setup cost per level, outermost to innermost",
                       "fixed cost per level (outer&rarr;inner)")),
      "Value" = c(
        as.character(s$d),
        goal_label(s$goal),
        constraint_txt,
        yes_no(s$integer),
        yes_no(s$enumerate),
        paste(signif(s$theta, 4), collapse = " / "),
        paste(signif(s$cost, 4), collapse = " / "),
        paste(signif(s$fixed, 4), collapse = " / ")
      ),
      check.names = FALSE
    )
  }, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  ## Flag when the on-screen inputs differ from the snapshot the results use, so
  ## the user knows a Calculate press is pending.
  output$stale_note <- renderUI({
    s <- snap()
    cur <- tryCatch(inputs(), error = function(e) NULL)
    stale <- is.null(cur) ||
      !isTRUE(length(cur$theta) == s$d) ||
      !isTRUE(all(cur$theta == s$theta)) ||
      !isTRUE(all(cur$cost == s$cost)) ||
      !isTRUE(length(cur$fixed) == length(s$fixed)) ||
      !isTRUE(all(cur$fixed == s$fixed)) ||
      !identical(input$goal, s$goal) ||
      !identical(input$constraint, s$constraint) ||
      !identical(input$integer, s$integer) ||
      !identical(input$enumerate, s$enumerate) ||
      !isTRUE(isTRUE(all.equal(input$budget, s$budget))) ||
      !isTRUE(isTRUE(all.equal(input$P_target, s$P_target)))
    if (isTRUE(stale)) {
      div(style = "color:#b30000; font-size:0.9em; margin-top:6px;",
          HTML("Inputs have changed. Press <b>Calculate</b> to update the results."))
    } else {
      div(style = "color:#0a7d0a; font-size:0.9em; margin-top:6px;",
          "Results are up to date.")
    }
  })

  headline_base <- reactive({
    des <- design()
    s <- snap()
    if (any(s$fixed > 0)) {
      inner <- any(s$fixed[-1] > 0)
      if (isTRUE(input$jargon)) {
        return(sprintf(paste0(
          "Detection probability: %.4f\nTotal cost: %.4g ",
          "(fixed %.4g + sampling %.4g)\n%s"),
          des$P1, des$C, des$fixed_total, des$C - des$fixed_total,
          if (inner) "Solved by numerical optimization (inner fixed costs)."
          else "Exact closed form (outermost fixed cost only)."))
      }
      return(sprintf(paste0(
        "Chance of detecting the target: %.4f\n",
        "Total cost: %.4g (setup %.4g + sampling %.4g)\n%s"),
        des$P1, des$C, des$fixed_total, des$C - des$fixed_total,
        if (inner) paste0("Found by searching for the best design, because ",
                          "setup costs below level 1 change it.")
        else paste0("Exact: a setup cost at level 1 only reduces the money ",
                    "left for sampling.")))
    }
    if (isTRUE(input$jargon)) {
      sprintf(paste0("Detection probability: %.4f\nTotal cost: %.4g\n",
                     "Price of a detection (\u03ba\u2081): %.4g\n",
                     "Goal: %s | %s counts"),
              des$P1, des$C, des$kappa1, des$goal,
              if (des$integer) "integer" else "continuous")
    } else {
      sprintf(paste0("Chance of detecting the target: %.4f\n",
                     "Total cost: %.4g\n",
                     "Cost per unit of detection strength (\u03ba\u2081): %.4g\n",
                     "Goal: %s, using %s"),
              des$P1, des$C, des$kappa1,
              if (des$goal == "detection") "chance of detection"
              else "number of positive samples",
              if (des$integer) "whole numbers" else "any amounts")
    }
  })

  output$design_table <- renderTable({
    if (has_setup()) {
      des <- design()
      d <- length(des$theta)
      out <- data.frame(seq_len(d), des$theta, des$cost, des$fixed, des$n)
      names(out) <- c("Level", lab_theta(), lab_cost(),
                      jx("One-time setup cost (fixed<sub>i</sub>)",
                         "fixed<sub>i</sub> (one-time cost)"),
                      lab_n())
      return(with_uncertainty(out, scen_des(), fill_scen(), 2, 5))
    }
    s <- summary(design())
    ## Relabel columns with Greek symbols and subscripts for display.
    out <- data.frame(s$level, s$theta, s$cost, s$n, s$hazard, s$kappa)
    names(out) <- c("Level", lab_theta(), lab_cost(), lab_n(), lab_h, lab_kappa)
    with_uncertainty(out, scen_des(), fill_scen(), 2, 4)
  }, digits = 4, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  output$frontier <- renderPlot({
    validate(need(!has_setup(), jg(
      "The budget chart assumes no setup costs, so it is not shown.",
      "The frontier assumes no fixed costs, so it is not shown.")))
    des <- design()
    kappa1 <- des$kappa1
    ## Smooth continuous frontier, P(B) = 1 - exp(-B / kappa1).
    sd <- scen_des()
    ## Keep the axis near the design's own curve, so a slow low-end curve
    ## runs off the right edge instead of squeezing the others.
    max_budget <- min(max(c(kappa1, sd$lower$kappa1, sd$upper$kappa1)),
                      3 * kappa1) * nats(0.999)
    Bc <- seq(0, max_budget, length.out = 400)
    Pc <- -expm1(-Bc / kappa1)
    graphics::plot(Bc, Pc, type = "l", lwd = 2, col = "black",
                   xlab = "Budget",
                   ylab = jg("Chance of detecting the target (detection probability)",
                             "Detection probability"),
                   ylim = c(0, 1))
    ## Integer step function: with the inner design fixed, each whole outermost
    ## unit costs C1 and the achievable detection jumps only at multiples of C1.
    ## P at n_1 outermost units is 1 - exp(-n_1 * h_1) = 1 - exp(-n_1 * C1 / kappa1).
    C1 <- des$C / max(des$n[1], 1)           # cost of one outermost unit
    if (is.finite(C1) && C1 > 0) {
      n1_max <- max(1, floor(max_budget / C1))
      n1_max <- min(n1_max, 2000)            # keep the step set tractable
      n1_seq <- 0:n1_max
      B_step <- n1_seq * C1
      P_step <- -expm1(-B_step / kappa1)
      ## Draw as a staircase: detection is flat from one unit's cost up to the
      ## next, then jumps.
      graphics::segments(B_step[-length(B_step)], P_step[-length(P_step)],
                         B_step[-1], P_step[-length(P_step)],
                         col = "grey55", lwd = 2)                 # flat treads
      graphics::segments(B_step[-1], P_step[-length(P_step)],
                         B_step[-1], P_step[-1],
                         col = "grey55", lwd = 1, lty = 2)        # risers
      graphics::points(B_step, P_step, pch = 19, cex = 0.5, col = "grey40")
    }
    ## Mark this design's point.
    if (des$C <= max_budget && des$P1 > 0) {
      graphics::points(des$C, des$P1, pch = 19, col = "firebrick", cex = 1.3)
      graphics::segments(des$C, 0, des$C, des$P1, lty = 3, col = "firebrick")
    }
    leg <- if (isTRUE(input$jargon)) {
      c("continuous frontier", "integer steps", "this design")
    } else {
      c("any amount (continuous frontier)", "whole numbers (integer steps)",
        "this design")
    }
    leg_col <- c("black", "grey55", "firebrick")
    leg_lwd <- c(2, 2, NA)
    leg_pch <- c(NA, NA, 19)
    leg_lty <- c(1, 1, NA)
    if (!is.null(sd)) {
      ## Shaded band between the low and high frontiers, then dashed edges.
      graphics::polygon(c(Bc, rev(Bc)),
                        c(-expm1(-Bc / sd$lower$kappa1),
                          rev(-expm1(-Bc / sd$upper$kappa1))),
                        col = grDevices::adjustcolor("steelblue", 0.15),
                        border = NA)
      graphics::lines(Bc, Pc, lwd = 2, col = "black")
      ## Dashed frontiers for the low and high detection chances.
      graphics::lines(Bc, -expm1(-Bc / sd$lower$kappa1), lty = 2, lwd = 2,
                      col = "steelblue")
      graphics::lines(Bc, -expm1(-Bc / sd$upper$kappa1), lty = 2, lwd = 2,
                      col = "darkorange")
      leg <- c(leg, jg("low end of the 95% range", "lower scenario"),
               jg("high end of the 95% range", "upper scenario"))
      leg_col <- c(leg_col, "steelblue", "darkorange")
      leg_lwd <- c(leg_lwd, 2, 2)
      leg_pch <- c(leg_pch, NA, NA)
      leg_lty <- c(leg_lty, 2, 2)
    }
    graphics::legend("bottomright", legend = leg, col = leg_col,
                     lwd = leg_lwd, lty = leg_lty, pch = leg_pch, bty = "n")
  })

  ## Readout of the point under the cursor. The x position is a budget; the
  ## detection probability on the curve is 1 - exp(-budget / kappa_1), eq (10),
  ## so this reports exactly the value the curve shows at the cursor.
  output$frontier_readout <- renderText({
    hv <- input$frontier_hover
    if (has_setup()) return("")
    if (is.null(hv) || is.null(hv$x)) {
      return("Hover over the curve to read a value.")
    }
    des <- design()
    budget <- max(hv$x, 0)
    detection <- detection_from_budget(des$kappa1, budget)
    out <- sprintf(jg("Budget = %.4g   ->   chance of detection = %.4f",
                      "Budget = %.4g   ->   detection probability = %.4f"),
                   budget, detection)
    sd <- scen_des()
    if (!is.null(sd)) {
      out <- paste0(out, sprintf(
        jg("  (low end %.4f, high end %.4f)", "  (lower %.4f, upper %.4f)"),
        detection_from_budget(sd$lower$kappa1, budget),
        detection_from_budget(sd$upper$kappa1, budget)))
    }
    out
  })

  output$identity_table <- renderTable({
    if (has_setup()) {
      return(data.frame(note = jx(
        "The balance check assumes no setup costs, so it is not shown.",
        "The audit assumes no fixed costs, so it is not shown.")))
    }
    id <- optimality_identity(design())
    if (nrow(id) == 0) {
      return(data.frame(note = "Single-level design: no inner levels to audit."))
    }
    ## Relabel A and B with what each term means (Kevin's request).
    out <- data.frame(id$level, id$A, id$B, id$diff)
    names(out) <- c("Level",
                    jx("Share of detection from units inside (A)",
                       "<i>A</i> (detection share inside)"),
                    jx("Share of spending on units inside (B)",
                       "<i>B</i> (cost share inside)"),
                    jx("Gap (A &minus; B)", "<i>A</i> &minus; <i>B</i>"))
    out
  }, digits = 4, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  ## Export a standalone, reproducible R script for the current design. Uses the
  ## computed snapshot so the script matches the on-screen results, not any
  ## unapplied edits.
  output$download_script <- downloadHandler(
    filename = function() "multidetectr_design.R",
    content = function(file) {
      s <- snap()
      if (any(s$fixed > 0)) {
        writeLines(build_fixed_cost_script(s$theta, s$cost, s$fixed, s$goal,
                                           s$constraint, s$budget,
                                           s$P_target, s$integer), file)
      } else {
        writeLines(build_script(s$theta, s$cost, s$goal, s$constraint,
                                s$budget, s$P_target, s$integer,
                                s$enumerate), file)
      }
    }
  )

  ## --- Compare against a user-supplied design (optimum vs alternative) ----- ##
  ## One count input per level, seeded from the current optimum so the user
  ## starts from the recommended design and edits it.
  output$alt_inputs <- renderUI({
    d <- input$d
    des <- tryCatch(design(), error = function(e) NULL)
    seed_n <- if (!is.null(des) && length(des$n) == d) round(des$n) else rep(1, d)
    lapply(seq_len(d), function(i) {
      end_t <- if (i == 1L) " (outermost)" else if (i == d) " (innermost)" else ""
      end_p <- if (i == 1L) ", outermost unit" else if (i == d) ", innermost unit" else ""
      numericInput(paste0("alt_n_", i),
                   HTML(jx(sprintf("Number to take (<i>n</i><sub>%d</sub>)%s", i, end_p),
                           sprintf("<i>n</i><sub>%d</sub>%s", i, end_t))),
                   value = seed_n[i], min = 0, step = 1)
    })
  })

  output$compare_table <- renderTable({
    req(isTRUE(input$compare_alt))
    des <- design()
    s <- snap()
    d <- s$d
    ## The count boxes are drawn by renderUI, so right after the box is ticked
    ## or the depth changes some do not exist yet (NULL). Read them with an NA
    ## fallback and wait until every one exists.
    alt_n <- vapply(seq_len(d), function(i) {
      v <- input[[paste0("alt_n_", i)]]
      if (is.null(v) || length(v) != 1L) NA_real_ else as.numeric(v)
    }, numeric(1))
    req(!any(is.na(alt_n)))
    validate(need(all(alt_n >= 0), "Counts must be zero or positive."))
    ## Detection and cost of the user's design, via the same package internals,
    ## on the same theta/cost the optimum was computed from (the snapshot).
    alt_P <- if (all(alt_n >= 1)) detection_recursion(s$theta, alt_n)$P1 else 0
    alt_C <- if (any(s$fixed > 0)) total_cost_fixed(s$cost, s$fixed, alt_n)
             else total_cost(s$cost, alt_n)
    out <- data.frame(
      c(jx("Best design", "Optimum (rule)"), "Your design"),
      c(paste(round(des$n), collapse = " / "),
        paste(round(alt_n), collapse = " / ")),
      c(des$P1, alt_P),
      c(des$C, alt_C))
    names(out) <- c("Design",
                    jx("Number to take (outermost to innermost)",
                       "Counts <i>n</i> (outer&rarr;inner)"),
                    jx("Chance of detection", "Detection"),
                    "Total cost")
    out
  }, digits = 4, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  ## =================================================================== ##
  ## Budget breakdown, shown only when the design carries setup costs.
  output$breakdown_section <- renderUI({
    if (!has_setup()) return(NULL)
    tagList(
      h4("Budget breakdown"),
      helpText(HTML(paste0(
        "This table shows how the budget splits between the setup costs and ",
        "the sampling that remains.\n",
        "The setup costs are added up over the whole design."))),
      tableOutput("breakdown_table"))
  })
  output$breakdown_table <- renderTable({
    des <- design()
    req(has_setup())
    rows <- data.frame(
      "Item" = c(jx("Total one-time setup cost (fixed cost)",
                    "Total one-time fixed cost"),
                 jx("Cost of the units you take (per-unit cost)",
                    "Per-unit sampling cost"),
                 "Total cost"),
      "Amount" = c(des$fixed_total, des$C - des$fixed_total, des$C),
      check.names = FALSE)
    if (!is.null(des$budget_effective)) {
      rows <- rbind(rows, data.frame(
        "Item" = jx("Money left for sampling after the level-1 setup cost",
                    "Budget left for sampling (after outermost fixed cost)"),
        "Amount" = des$budget_effective, check.names = FALSE))
    }
    rows
  }, digits = 4, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  ## =================================================================== ##
  ## Tab 2: multispecies assemblage                                      ##
  ## =================================================================== ##

  ## Editable state: a theta matrix (targets x levels + weight) and a shared
  ## cost row, held in reactiveVals so edits, slider changes, and CSV uploads
  ## all update one source of truth.
  m_theta <- reactiveVal(NULL)
  m_cost  <- reactiveVal(NULL)

  ## (Re)build default tables when the depth or target-count sliders change,
  ## preserving overlapping values where possible.
  observeEvent(list(input$m_d, input$m_targets), {
    req(input$m_d, input$m_targets)   # sliders not yet rendered
    d <- input$m_d
    nt <- input$m_targets
    old <- m_theta()
    ## Default theta: make species DIFFER so the "hardest target binds the
    ## design" behaviour is visible out of the box, rather than an all-0.5 table.
    ## Deterministic (so the app is reproducible): each species gets a base
    ## detectability stepped across a range, with a mild rise toward the inner
    ## levels; everything clamped to (0, 1). Users still edit freely.
    base <- if (nt == 1L) 0.5 else seq(0.3, 0.7, length.out = nt)
    level_adj <- if (d == 1L) 0 else 0.05 * (seq_len(d) - (d + 1) / 2)
    th <- outer(base, level_adj, `+`)
    th <- pmin(pmax(th, 0.05), 0.95)
    wt <- rep(1, nt)
    if (!is.null(old)) {
      ro <- min(nrow(old$theta), nt)
      co <- min(ncol(old$theta), d)
      th[seq_len(ro), seq_len(co)] <- old$theta[seq_len(ro), seq_len(co),
                                                 drop = FALSE]
      wt[seq_len(ro)] <- old$weight[seq_len(ro)]
    }
    rownames(th) <- paste0("target_", seq_len(nt))
    m_theta(list(theta = th, weight = wt))

    oldc <- m_cost()
    cst <- default_costs(d)
    if (!is.null(oldc)) {
      co <- min(length(oldc), d)
      cst[seq_len(co)] <- oldc[seq_len(co)]
    }
    m_cost(cst)
  }, ignoreInit = FALSE)

  ## Render the editable theta + weight table.
  output$m_theta_table <- DT::renderDT({
    st <- m_theta()
    req(st)
    df <- data.frame(target = rownames(st$theta),
                     round(st$theta, 3),
                     weight = st$weight,
                     check.names = FALSE)
    ## Greek + subscript column headers (HTML; escape = FALSE below renders them),
    ## with the outermost/innermost ends marked so the direction is unambiguous.
    dlev <- ncol(st$theta)
    theta_hdr <- vapply(seq_len(dlev), function(i) {
      end_t <- if (i == 1L) " (outermost)" else if (i == dlev) " (innermost)" else ""
      end_p <- if (i == 1L) ", outermost unit" else if (i == dlev) ", innermost unit" else ""
      jx(paste0("Detection chance (&theta;<sub>", i, "</sub>)", end_p),
         paste0("&theta;<sub>", i, "</sub>", end_t))
    }, character(1))
    colnames(df) <- c("target", theta_hdr, jx("Weight (<i>w</i>)", "<i>w</i> (weight)"))
    DT::datatable(df, rownames = FALSE, editable = "cell", escape = FALSE,
                  options = list(dom = "t", paging = FALSE, ordering = FALSE))
  }, server = TRUE)

  ## Apply edits to the theta table back into state.
  observeEvent(input$m_theta_table_cell_edit, {
    info <- input$m_theta_table_cell_edit
    st <- m_theta()
    j <- info$col            # 0-based: 0 = target name, 1..d = theta, d+1 = weight
    d <- ncol(st$theta)
    val <- suppressWarnings(as.numeric(info$value))
    if (j == 0) {
      rownames(st$theta)[info$row] <- as.character(info$value)
    } else if (j >= 1 && j <= d) {
      if (!is.na(val)) st$theta[info$row, j] <- min(max(val, 1e-3), 1 - 1e-3)
    } else if (j == d + 1) {
      if (!is.na(val) && val >= 0) st$weight[info$row] <- val
    }
    m_theta(st)
  })

  ## Render the editable shared-cost row.
  output$m_cost_table <- DT::renderDT({
    cst <- m_cost()
    req(cst)
    df <- as.data.frame(as.list(cst))
    ## Greek/italic + subscript headers for the shared per-level costs, with the
    ## outermost/innermost ends marked.
    dlev <- length(cst)
    colnames(df) <- vapply(seq_along(cst), function(i) {
      end_t <- if (i == 1L) " (outermost)" else if (i == dlev) " (innermost)" else ""
      end_p <- if (i == 1L) ", outermost unit" else if (i == dlev) ", innermost unit" else ""
      jx(paste0("Cost per unit (<i>c</i><sub>", i, "</sub>)", end_p),
         paste0("<i>c</i><sub>", i, "</sub>", end_t))
    }, character(1))
    DT::datatable(df, rownames = FALSE, editable = "cell", escape = FALSE,
                  options = list(dom = "t", paging = FALSE, ordering = FALSE))
  }, server = TRUE)

  observeEvent(input$m_cost_table_cell_edit, {
    info <- input$m_cost_table_cell_edit
    cst <- m_cost()
    val <- suppressWarnings(as.numeric(info$value))
    if (!is.na(val) && val > 0) cst[info$col + 1] <- val
    m_cost(cst)
  })

  ## CSV upload: columns target, theta_1..theta_d, weight. Replaces the tables.
  observeEvent(input$m_csv, {
    df <- tryCatch(utils::read.csv(input$m_csv$datapath, check.names = FALSE),
                   error = function(e) NULL)
    validate(need(!is.null(df), "Could not read the CSV file."))
    theta_cols <- grep("^theta_", names(df), value = TRUE)
    validate(need(length(theta_cols) >= 1,
                  "CSV needs columns theta_1 ... theta_d."))
    th <- as.matrix(df[, theta_cols, drop = FALSE])
    storage.mode(th) <- "double"
    rn <- if ("target" %in% names(df)) as.character(df$target) else
      paste0("target_", seq_len(nrow(df)))
    rownames(th) <- rn
    wt <- if ("weight" %in% names(df)) as.numeric(df$weight) else
      rep(1, nrow(df))
    ## Sync the sliders to the uploaded dimensions, then set state.
    updateSliderInput(session, "m_d", value = ncol(th))
    updateSliderInput(session, "m_targets", value = nrow(th))
    m_theta(list(theta = th, weight = wt))
  })

  ## Downloadable CSV template matching the current dimensions.
  output$m_template <- downloadHandler(
    filename = function() "multidetectr_targets_template.csv",
    content = function(file) {
      d <- input$m_d
      nt <- input$m_targets
      df <- data.frame(target = paste0("target_", seq_len(nt)))
      for (i in seq_len(d)) df[[paste0("theta_", i)]] <- 0.5
      df$weight <- 1
      utils::write.csv(df, file, row.names = FALSE)
    }
  )

  ## Snapshot the assemblage inputs on Calculate (and once on load), so the
  ## design, the frontier, and the "inputs used" table all read one frozen copy
  ## and a mid-edit DT cell cannot drive the results (F5 fix).
  m_snap <- eventReactive(input$m_calc, {
    list(theta = m_theta(), cost = m_cost(), budget = input$m_budget,
         integer = input$m_integer)
  }, ignoreNULL = FALSE)

  ## Run the assemblage allocation on the frozen snapshot.
  m_design <- reactive({
    s <- m_snap()
    st <- s$theta
    cst <- s$cost
    req(st, cst, ncol(st$theta) == length(cst))
    validate(
      need(all(st$theta > 0 & st$theta < 1),
           "Every detection chance (theta) must be between 0 and 1."),
      need(all(cst > 0), "Every cost must be positive."),
      need(all(st$weight >= 0) && any(st$weight > 0),
           "Weights must be non-negative and not all zero."),
      need(!is.na(s$budget) && s$budget > 0,
           "Budget must be positive.")
    )
    tryCatch(
      allocate_assemblage(st$theta, cst, budget = s$budget,
                          weight = st$weight, integer = s$integer),
      error = function(e)
        validate(need(FALSE, solve_error_text(e)))
    )
  })

  ## Table of the inputs the current assemblage results were computed from.
  output$m_inputs_used <- renderTable({
    s <- m_snap()
    st <- s$theta
    cst <- s$cost
    req(st, cst)
    nt <- nrow(st$theta)
    dlev <- ncol(st$theta)
    ## One row per target: name, its theta across levels, and weight.
    rows <- lapply(seq_len(nt), function(t) {
      data.frame(
        "Target"  = rownames(st$theta)[t],
        "&theta; (outer&rarr;inner)" = paste(signif(st$theta[t, ], 4),
                                              collapse = " / "),
        "Weight"  = signif(st$weight[t], 4),
        check.names = FALSE
      )
    })
    tdf <- do.call(rbind, rows)
    ## Append shared-cost and budget rows.
    foot <- data.frame(
      "Target"  = c(jx("shared cost per unit (<i>c</i>), outermost to innermost",
                       "shared cost <i>c</i> (outer&rarr;inner)"), "budget"),
      "&theta; (outer&rarr;inner)" = c(paste(signif(cst, 4), collapse = " / "),
                                       ""),
      "Weight"  = c("", signif(s$budget, 4)),
      check.names = FALSE
    )
    out <- rbind(tdf, foot)
    names(out) <- c("Target",
                    jx("Detection chance (&theta;) per level, outermost to innermost",
                       "&theta; (outer&rarr;inner)"),
                    "Weight")
    out
  }, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  ## Flag when the on-screen assemblage inputs differ from the computed snapshot.
  output$m_stale_note <- renderUI({
    s <- m_snap()
    cur_theta <- m_theta(); cur_cost <- m_cost()
    stale <- is.null(cur_theta) || is.null(cur_cost) ||
      !isTRUE(all.equal(cur_theta$theta, s$theta$theta)) ||
      !isTRUE(all.equal(cur_theta$weight, s$theta$weight)) ||
      !isTRUE(all.equal(cur_cost, s$cost)) ||
      !isTRUE(isTRUE(all.equal(input$m_budget, s$budget))) ||
      !identical(input$m_integer, s$integer)
    if (isTRUE(stale)) {
      div(style = "color:#b30000; font-size:0.9em; margin-top:6px;",
          HTML("Inputs have changed. Press <b>Calculate</b> to update the results."))
    } else {
      div(style = "color:#0a7d0a; font-size:0.9em; margin-top:6px;",
          "Results are up to date.")
    }
  })

  output$m_headline <- renderText({
    des <- m_design()
    if (isTRUE(input$jargon)) {
      sprintf(paste0("Weighted detection D: %.4f\nTotal cost: %.4g\n",
                     "%d targets | depth %d | %s counts"),
              des$D, des$C, nrow(des$theta), ncol(des$theta),
              if (des$integer) "integer" else "continuous")
    } else {
      sprintf(paste0("Overall chance of detection (weighted, D): %.4f\n",
                     "Total cost: %.4g\n",
                     "%d targets, %d levels, %s"),
              des$D, des$C, nrow(des$theta), ncol(des$theta),
              if (des$integer) "whole numbers" else "any amounts")
    }
  })

  output$m_design_table <- renderTable({
    des <- m_design()
    d <- ncol(des$theta)
    out <- data.frame(seq_len(d), des$cost, des$n)
    names(out) <- c("Level", lab_cost(), lab_n())
    out
  }, digits = 4, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  output$m_target_table <- renderTable({
    des <- m_design()
    tg <- des$targets
    tg$binds <- ifelse(seq_len(nrow(tg)) == des$binding,
                       jx("&larr; steers the design", "&larr; binds"), "")
    ## Technical wording labels each target with its subscripted index t_i plus
    ## its name, e.g. "t_1: silver carp"; plain wording shows just the name.
    target_label <- jx(tg$target,
                       paste0("<i>t</i><sub>", seq_len(nrow(tg)), "</sub>: ",
                              tg$target))
    out <- data.frame(target_label, tg$weight, tg$P1, tg$lambda, tg$binds)
    names(out) <- c(jx("Target", "Target (<i>t</i>)"), "Weight",
                    jx("Chance of detection", "Detection"),
                    jx("Miss weight (&lambda;)", "&lambda; (miss-weight)"), " ")
    out
  }, digits = 4, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  ## Reproducible script for the assemblage design. Uses the computed snapshot so
  ## the script matches the on-screen results, not unapplied table edits.
  output$m_download_script <- downloadHandler(
    filename = function() "multidetectr_assemblage.R",
    content = function(file) {
      s <- m_snap()
      st <- s$theta
      writeLines(build_assemblage_script(st$theta, st$weight, s$cost,
                                         s$budget, s$integer),
                 file)
    }
  )

  ## Assemblage cost-detection frontier (Pareto analogue): re-optimize the shared
  ## design across a grid of budgets and plot weighted detection D vs cost.
  output$m_frontier <- renderPlot({
    s <- m_snap()
    st <- s$theta
    cst <- s$cost
    req(st, cst, ncol(st$theta) == length(cst),
        all(st$theta > 0 & st$theta < 1), all(cst > 0),
        any(st$weight > 0), !is.na(s$budget), s$budget > 0)
    ## A budget grid spanning from a small design to ~2x the current budget, so
    ## the current point sits inside the plotted range.
    bmax <- max(s$budget * 2, s$budget + sum(cst))
    budgets <- seq(sum(cst), bmax, length.out = 40)
    pts <- lapply(budgets, function(b) {
      des <- tryCatch(
        allocate_assemblage(st$theta, cst, budget = b, weight = st$weight,
                            integer = s$integer),
        error = function(e) NULL)
      if (is.null(des) || des$n[1] < 1) return(NULL)
      c(cost = des$C, D = des$D)
    })
    pts <- do.call(rbind, pts[!vapply(pts, is.null, logical(1))])
    validate(need(!is.null(pts) && nrow(pts) >= 2,
                  jg(paste0("The budget is too small to draw this chart. ",
                            "Raise the budget or lower the costs."),
                     paste0("Too few feasible budgets to draw the ",
                            "frontier. Raise the budget or lower the ",
                            "costs."))))
    graphics::plot(pts[, "cost"], pts[, "D"], type = "b", pch = 19, cex = 0.5,
                   col = "steelblue", lwd = 2,
                   xlab = "Total cost",
                   ylab = jg("Overall chance of detection (weighted detection, D)",
                             "Weighted detection D"),
                   ylim = c(0, 1))
    cur <- tryCatch(m_design(), error = function(e) NULL)
    if (!is.null(cur) && cur$n[1] >= 1) {
      graphics::points(cur$C, cur$D, pch = 19, col = "firebrick", cex = 1.3)
      graphics::segments(cur$C, 0, cur$C, cur$D, lty = 3, col = "firebrick")
      graphics::legend("bottomright",
                       legend = jg(c("best design at each budget (re-optimized)",
                                     "current budget"),
                                   c("re-optimized frontier", "current budget")),
                       col = c("steelblue", "firebrick"),
                       lwd = c(2, NA), pch = c(19, 19), bty = "n")
    }
  })

  ## =================================================================== ##
  ## Tab 3: branches (complementary methods or places)                   ##
  ## =================================================================== ##

  ## The user supplies intuitive quantities -- a per-UNIT detection probability
  ## for each target x branch, and a per-branch unit cost -- and we convert to
  ## the hazard-per-dollar rate the rule needs. One unit of branch k costs
  ## cost_k and delivers hazard -log(1 - p_tk) nats against target t, so
  ## rate_tk = -log(1 - p_tk) / cost_k. Nats never appear in the UI.
  b_prob <- reactiveVal(NULL)   # targets x branches per-unit detection probs
  b_cost <- reactiveVal(NULL)   # per-branch unit cost

  ## (Re)build defaults when the target/branch counts change, keeping overlap.
  observeEvent(list(input$b_targets, input$b_branches), {
    req(input$b_targets, input$b_branches)   # sliders not yet rendered
    nt <- input$b_targets
    nk <- input$b_branches
    oldp <- b_prob()
    ## Default probabilities: make DIFFERENT targets favour DIFFERENT branches,
    ## so the "spread the budget" behaviour shows out of the box rather than the
    ## trivial case where one branch is best for everyone. Deterministic.
    if (nt == 1L) {
      p <- matrix(round(seq(0.6, 0.2, length.out = nk), 2), nrow = 1)
    } else {
      hi <- 0.6; lo <- 0.2
      p <- matrix(lo, nrow = nt, ncol = nk)
      for (t in seq_len(nt)) {
        peak <- ((t - 1) %% nk) + 1          # each target's preferred branch
        p[t, ] <- round(lo + (hi - lo) * (0.4 ^ abs(seq_len(nk) - peak)), 2)
      }
    }
    if (!is.null(oldp)) {
      ro <- min(nrow(oldp), nt); co <- min(ncol(oldp), nk)
      p[seq_len(ro), seq_len(co)] <- oldp[seq_len(ro), seq_len(co), drop = FALSE]
    }
    rownames(p) <- paste0("target_", seq_len(nt))
    colnames(p) <- paste0("branch_", seq_len(nk))
    b_prob(p)

    oldc <- b_cost()
    cst <- rep(50, nk)                       # a plausible default unit cost
    if (!is.null(oldc)) {
      co <- min(length(oldc), nk)
      cst[seq_len(co)] <- oldc[seq_len(co)]
    }
    b_cost(cst)
  }, ignoreInit = FALSE)

  ## Editable per-unit detection-probability table.
  output$b_prob_table <- DT::renderDT({
    p <- b_prob(); req(p)
    df <- data.frame(target = rownames(p), p, check.names = FALSE)
    colnames(df) <- c("target",
                         jx(paste0("option ", seq_len(ncol(p))),
                            paste0("branch ", seq_len(ncol(p)))))
    DT::datatable(df, rownames = FALSE, editable = "cell", escape = FALSE,
                  options = list(dom = "t", paging = FALSE, ordering = FALSE))
  }, server = TRUE)

  observeEvent(input$b_prob_table_cell_edit, {
    info <- input$b_prob_table_cell_edit
    p <- b_prob()
    j <- info$col            # 0 = target name, 1.. = branch probabilities
    val <- suppressWarnings(as.numeric(info$value))
    if (j == 0) {
      rownames(p)[info$row] <- as.character(info$value)
      b_prob(p)
    } else if (!is.na(val) && val >= 0 && val < 1) {
      p[info$row, j] <- val   # keep in [0, 1); 1 would be infinite hazard
      b_prob(p)
    } else {
      ## Reject out-of-range or non-numeric entries with a visible message, and
      ## re-render so the cell reverts to its previous value (rather than
      ## silently keeping the bad edit on screen).
      showNotification(
        paste0("A per-unit detection probability must be a number from 0 up to ",
               "(but not including) 1. A probability of 1 would mean one unit ",
               "always detects, which is an infinite detection rate. ",
               "Keeping the previous value."),
        type = "warning", duration = 8)
      b_prob(p)   # unchanged; triggers a re-render that restores the cell
    }
  })

  ## Editable per-branch unit-cost row.
  output$b_cost_table <- DT::renderDT({
    cst <- b_cost(); req(cst)
    df <- as.data.frame(as.list(cst))
    colnames(df) <- jx(paste0("option ", seq_along(cst), " ($ per unit)"),
                         paste0("branch ", seq_along(cst), " ($/unit)"))
    DT::datatable(df, rownames = FALSE, editable = "cell", escape = FALSE,
                  options = list(dom = "t", paging = FALSE, ordering = FALSE))
  }, server = TRUE)

  observeEvent(input$b_cost_table_cell_edit, {
    info <- input$b_cost_table_cell_edit
    cst <- b_cost()
    val <- suppressWarnings(as.numeric(info$value))
    if (!is.na(val) && val > 0) cst[info$col + 1] <- val
    b_cost(cst)
  })

  ## Snapshot the branch inputs on Calculate (and once on load), so the result,
  ## the share table/plot, and the "inputs used" table all read one frozen copy
  ## and a mid-edit DT cell cannot drive the results (F5 fix).
  b_snap <- eventReactive(input$b_calc, {
    list(prob = b_prob(), cost = b_cost(), budget = input$b_budget)
  }, ignoreNULL = FALSE)

  ## Convert probability + cost to the hazard-per-dollar rate the rule needs,
  ## from the frozen snapshot.
  b_rate_mat <- reactive({
    s <- b_snap()
    p <- s$prob; cst <- s$cost
    req(p, cst, ncol(p) == length(cst))
    validate(
      need(all(p >= 0 & p < 1),
           "Each detection probability must be at least 0 and less than 1."),
      need(all(cst > 0), "Each unit cost must be positive.")
    )
    ## rate_tk = -log(1 - p_tk) / cost_k
    r <- sweep(-log1p(-p), 2, cst, "/")
    rownames(r) <- rownames(p)
    colnames(r) <- colnames(p)
    r
  })

  b_result <- reactive({
    r <- b_rate_mat()
    s <- b_snap()
    req(!is.na(s$budget), s$budget > 0)
    validate(need(any(r > 0),
                  "At least one detection probability must be above 0."))
    tryCatch(
      allocate_branches(rate = r, budget = s$budget),
      error = function(e)
        validate(need(FALSE, solve_error_text(e))))
  })

  ## Table of the inputs the current branch results were computed from.
  output$b_inputs_used <- renderTable({
    s <- b_snap()
    p <- s$prob; cst <- s$cost
    req(p, cst)
    nt <- nrow(p); nk <- ncol(p)
    ## One row per target: name and its per-branch detection probabilities.
    rows <- lapply(seq_len(nt), function(t) {
      data.frame(
        "Target" = rownames(p)[t],
        "Per-unit detection by branch" = paste(signif(p[t, ], 4),
                                                collapse = " / "),
        check.names = FALSE
      )
    })
    tdf <- do.call(rbind, rows)
    foot <- data.frame(
      "Target" = c(jx("unit cost by option ($)", "unit cost by branch ($)"),
                  "budget ($)"),
      "Per-unit detection by branch" = c(paste(signif(cst, 4), collapse = " / "),
                                         signif(s$budget, 4)),
      check.names = FALSE
    )
    out <- rbind(tdf, foot)
    names(out) <- c("Target",
                    jx("Chance that one unit detects it, by option",
                       "Per-unit detection by branch"))
    out
  }, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  ## Flag when the on-screen branch inputs differ from the computed snapshot.
  output$b_stale_note <- renderUI({
    s <- b_snap()
    cur_p <- b_prob(); cur_c <- b_cost()
    stale <- is.null(cur_p) || is.null(cur_c) ||
      !isTRUE(all.equal(cur_p, s$prob)) ||
      !isTRUE(all.equal(cur_c, s$cost)) ||
      !isTRUE(isTRUE(all.equal(input$b_budget, s$budget)))
    if (isTRUE(stale)) {
      div(style = "color:#b30000; font-size:0.9em; margin-top:6px;",
          HTML("Inputs have changed. Press <b>Calculate</b> to update the results."))
    } else {
      div(style = "color:#0a7d0a; font-size:0.9em; margin-top:6px;",
          "Results are up to date.")
    }
  })

  output$b_headline <- renderText({
    res <- b_result()
    if (isTRUE(input$jargon)) {
      regime_txt <- c(
        dominance = "one branch is best for every target (dominance)",
        `small-budget` = "small-budget regime (weighted average over targets)",
        `large-budget` = "large-budget regime (the branch's worst target decides)")
      sprintf(paste0("Weighted detection: %.4f\n%s\nTheorem 2 regime: %s"),
              res$detection,
              if (res$concentrate)
                "Concentrate: put the whole budget on the single best branch."
              else
                "Spread: split the budget across branches (shares below).",
              regime_txt[[res$regime]])
    } else {
      regime_txt <- c(
        dominance = "one option is best for every target",
        `small-budget` = paste0("at this budget, the option with the best ",
                                "average across targets wins"),
        `large-budget` = paste0("at this budget, each option is judged by ",
                                "its weakest target"))
      ## With equal weights the objective is a sum over targets, so it is the
      ## expected number of targets detected (at most the number of targets),
      ## not a single probability.
      sprintf(paste0("Expected number of targets detected: %.2f of %d\n",
                     "%s\nWhy: %s"),
              res$detection, nrow(b_snap()$prob),
              if (res$concentrate)
                "Put the whole budget on the single best option."
              else
                "Split the budget across the options (shares below).",
              regime_txt[[res$regime]])
    }
  })

  output$b_share_table <- renderTable({
    res <- b_result()
    s <- b_snap()
    cst <- s$cost
    amount <- res$share * s$budget
    out <- data.frame(
      jx(sub("^branch_", "option_", names_or_index(s$prob)),
         names_or_index(s$prob)),
      res$share, amount, floor(amount / cst))
    names(out) <- c(jx("Option", "Branch"),
                    jx("Share of budget", "Budget share"),
                    "Budget amount ($)",
                    jx("Units you can buy", "Units (amount/cost)"))
    out
  }, digits = 4, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  output$b_share_plot <- renderPlot({
    res <- b_result()
    s <- b_snap()
    graphics::barplot(res$share, names.arg = colnames(s$prob),
                      ylab = "Share of budget", ylim = c(0, 1),
                      col = "steelblue", border = NA)
  })

  output$b_download_script <- downloadHandler(
    filename = function() "multidetectr_branches.R",
    content = function(file) {
      s <- b_snap()
      writeLines(build_branches_script(s$prob, s$cost, s$budget),
                 file)
    }
  )

  ## =================================================================== ##
  ## Tab 4: estimate detection chances (rough Beta calculator)           ##
  ## =================================================================== ##

  ## One positive unit at each inner level (not pooled), for wider intervals;
  ## see the Overview's worked example.
  lake_example <- data.frame(successes = c(3, 2, 3), trials = c(10, 5, 6))

  ## Worked example in the Overview, computed with the same function.
  output$est_example <- renderTable({
    est <- estimate_theta(lake_example$successes, lake_example$trials)
    theta_table(est, c("Level 1: sites", "Level 2: bottles",
                       "Level 3: lab replicates"))
  }, digits = 3, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  e_counts <- reactiveVal(lake_example)
  e_tick <- reactiveVal(0)    # forces the table to redraw after a bad edit

  ## Keep existing rows when the depth changes; new rows start at 5 of 10.
  observeEvent(input$e_d, {
    d <- input$e_d
    old <- e_counts()
    new <- data.frame(successes = rep(5, d), trials = rep(10, d))
    keep <- seq_len(min(nrow(old), d))
    new$successes[keep] <- old$successes[keep]
    new$trials[keep] <- old$trials[keep]
    e_counts(new)
  }, ignoreInit = TRUE)

  observeEvent(input$e_example, {
    e_counts(lake_example)
    updateSliderInput(session, "e_d", value = 3L)
  })

  output$e_table <- DT::renderDT({
    e_tick()
    cts <- e_counts()
    req(cts)
    df <- data.frame(level_names(nrow(cts)), cts$successes, cts$trials)
    colnames(df) <- c("Level",
                      jx("Successes", "Successes (<i>x</i>)"),
                      jx("Trials", "Trials (<i>n</i>)"))
    DT::datatable(df, rownames = FALSE, escape = FALSE,
                  editable = list(target = "cell",
                                  disable = list(columns = 0)),
                  options = list(dom = "t", paging = FALSE, ordering = FALSE))
  }, server = TRUE)

  observeEvent(input$e_table_cell_edit, {
    info <- input$e_table_cell_edit
    cts <- e_counts()
    val <- suppressWarnings(as.numeric(info$value))
    j <- info$col   # 0 = level label, 1 = successes, 2 = trials
    if (j %in% c(1, 2) && info$row <= nrow(cts) && !is.na(val) && val >= 0) {
      if (j == 1) cts$successes[info$row] <- val else cts$trials[info$row] <- val
      if (cts$successes[info$row] > cts$trials[info$row]) {
        showNotification(paste0(
          "Successes cannot be more than trials. Level ", info$row, " has ",
          signif(cts$successes[info$row], 4), " successes in ",
          signif(cts$trials[info$row], 4), " trials, so the edit was not ",
          "kept."), type = "warning", duration = 8)
        e_tick(e_tick() + 1)
        return()
      }
      e_counts(cts)
    } else {
      showNotification("Enter a number that is zero or larger.",
                       type = "warning", duration = 6)
      e_tick(e_tick() + 1)
    }
  })

  ## Freeze the counts when Calculate is pressed (and once on load), as on the
  ## other tabs, so a half-edited cell never drives the results.
  e_snap <- eventReactive(input$e_calc, {
    list(counts = e_counts())
  }, ignoreNULL = FALSE)

  e_est <- reactive({
    cts <- e_snap()$counts
    validate(
      need(all(is.finite(cts$successes)) && all(is.finite(cts$trials)),
           "Enter a number in every cell."),
      need(all(cts$trials > 0),
           "Trials must be greater than 0 at every level."),
      need(all(cts$successes >= 0 & cts$successes <= cts$trials),
           paste0("Successes must be between 0 and the number of trials ",
                  "at every level."))
    )
    estimate_theta(cts$successes, cts$trials)
  })

  output$e_stale_note <- renderUI({
    s <- e_snap()
    if (!isTRUE(all.equal(e_counts(), s$counts, check.attributes = FALSE))) {
      div(style = "color:#b30000; font-size:0.9em; margin-top:6px;",
          HTML("Inputs have changed. Press <b>Calculate</b> to update the results."))
    } else {
      div(style = "color:#0a7d0a; font-size:0.9em; margin-top:6px;",
          "Results are up to date.")
    }
  })

  output$e_results <- renderTable({
    est <- e_est()
    theta_table(est, level_names(nrow(est)))
  }, digits = 3, sanitize.text.function = identity,
     sanitize.colnames.function = identity)

  output$e_plot <- renderPlot({
    est <- e_est()
    d <- nrow(est)
    ttl <- vapply(seq_len(d), function(i) {
      if (d == 1L) {
        jg("Level 1 (the only level)", "Level 1 (the only level)")
      } else if (i == 1L) {
        jg("Level 1 (outermost unit)", "Level 1 (outermost)")
      } else if (i == d) {
        jg(sprintf("Level %d (innermost unit)", i),
           sprintf("Level %d (innermost)", i))
      } else {
        sprintf("Level %d", i)
      }
    }, character(1))
    plot(est, main = ttl,
         xlab = jg("Detection chance (\u03b8)", "\u03b8 (detectability)"),
         ylab = jg("How likely each value is", "Posterior density"))
  }, height = function() {
    d <- tryCatch(nrow(e_snap()$counts), error = function(e) 3L)
    260 * ceiling(max(1, d) / 3)
  })

  ## ---- Uncertainty on the Single species tab ---------------------------
  ## Best design for one theta vector, with or without setup costs, or NULL
  ## if it cannot be solved.
  solve_one <- function(s, theta) {
    setup <- any(s$fixed > 0)
    if (s$goal == "count" && s$constraint != "budget") return(NULL)
    if (setup && s$goal == "count" && any(s$fixed[-1] > 0)) return(NULL)
    args <- list(theta = theta, cost = s$cost, goal = s$goal,
                 integer = isTRUE(s$integer))
    if (s$constraint == "budget") args$budget <- s$budget
    else args$P_target <- s$P_target
    if (setup) args$fixed <- s$fixed
    fn <- if (setup) allocate_fixed_cost else allocate
    tryCatch(suppressWarnings(do.call(fn, args)), error = function(e) NULL)
  }
  ## Solve the mean, lower, and upper scenarios. Returns a named list of three
  ## designs, or NULL when the scenarios are off, were not sent, do not match
  ## the depth, or cannot be solved.
  scen_solve <- function(s, on) {
    sc <- fill_scen()
    if (!isTRUE(on) || is.null(sc) || ncol(sc) != s$d) return(NULL)
    res <- lapply(c(mean = "mean", lower = "lower", upper = "upper"),
                  function(k) solve_one(s, sc[k, ]))
    if (any(vapply(res, is.null, logical(1)))) return(NULL)
    res
  }
  scen_des <- reactive(scen_solve(snap(), input$show_uncert))

  ## Add the detection-chance range and the low and high counts to a design
  ## table. `theta_col` and `n_col` are the positions of the theta and n columns.
  with_uncertainty <- function(out, des, sc, theta_col, n_col) {
    if (is.null(des) || is.null(sc)) return(out)
    fmt <- function(v) format(round(v, 1), trim = TRUE, drop0trailing = TRUE)
    rng <- paste(format(sc["lower", ], trim = TRUE), "to",
                 format(sc["upper", ], trim = TRUE))
    res <- data.frame(row.names = seq_len(nrow(out)))
    for (j in seq_along(out)) {
      res[[names(out)[j]]] <- out[[j]]
      if (j == theta_col) {
        res[[jx("95% range", "95% interval")]] <- rng
      }
      if (j == n_col) {
        all_n <- rbind(des$mean$n, des$lower$n, des$upper$n)
        lo <- apply(all_n, 2, min)
        hi <- apply(all_n, 2, max)
        res[[jx("Number to take, range", "<i>n</i> range (scenarios)")]] <-
          ifelse(lo == hi, fmt(lo), paste(fmt(lo), "to", fmt(hi)))
      }
    }
    res
  }

  ## One extra headline line with the detection and cost of the two scenarios.
  scen_headline <- function(des) {
    if (is.null(des)) return("")
    if (isTRUE(input$jargon)) {
      sprintf(paste0("\nScenarios (lower, upper): detection %.4f, %.4f; ",
                     "total cost %.4g, %.4g"),
              des$lower$P1, des$upper$P1, des$lower$C, des$upper$C)
    } else {
      sprintf(paste0("\nIf the detection chances are at the low end or the ",
                     "high end: chance of detection %.3f or %.3f; total ",
                     "cost %.4g or %.4g"),
              des$lower$P1, des$upper$P1, des$lower$C, des$upper$C)
    }
  }
  output$headline   <- renderText(paste0(headline_base(),
                                         scen_headline(scen_des())))

  ## Summary of the three scenario designs (used with setup costs).
  scen_summary <- function(des, sc) {
    out <- data.frame(
      Scenario = c(jx("Average (mean)", "Posterior mean"),
                   jx("Low end of the 95% range", "Lower 95% bound"),
                   jx("High end of the 95% range", "Upper 95% bound")),
      theta = apply(sc, 1, function(v) paste(format(v, trim = TRUE),
                                             collapse = ", ")),
      n = vapply(des, function(x) {
        paste(format(round(x$n, 1), trim = TRUE, drop0trailing = TRUE),
              collapse = ", ")
      }, character(1)),
      P1 = sprintf("%.3f", vapply(des, function(x) x$P1, numeric(1))),
      C = sprintf("%.0f", vapply(des, function(x) x$C, numeric(1))),
      check.names = FALSE, stringsAsFactors = FALSE)
    names(out) <- c("Scenario",
                    jx("Detection chances", "&theta; per level"),
                    jx("Number to take, by level", "<i>n</i> per level"),
                    jx("Chance of detection", "Detection"),
                    jx("Total cost", "Total cost"))
    out
  }

  ## ---- More uncertainty views on the single-species tabs -------------
  ## Risk lines, chance of reaching a target, a one-level-at-a-time chart,
  ## and per-level intervals.
  unc_tabs <- list(
    main = list(pre = "", on = "show_uncert", des = function() design(),
                snap = function() snap()))


  ## Detection probability of design `n` for every row of `draws`
  ## (equations (1) and (2), vectorized over the rows).
  p_draws <- function(draws, n) {
    d <- ncol(draws)
    if (n[1] < 1) return(rep(0, nrow(draws)))
    P <- 1 - (1 - draws[, d])^n[d]
    if (d >= 2) for (i in (d - 1):1) P <- 1 - (1 - draws[, i] * P)^n[i]
    P
  }

  for (tb in names(unc_tabs)) local({
    kind <- tb
    tt <- unc_tabs[[tb]]
    pre <- tt$pre

    output[[paste0(pre, "unc_more")]] <- renderUI({
      if (!isTRUE(input[[tt$on]]) || is.null(fill_scen())) return(NULL)
      tagList(
        h4(HTML(jx("How sure can you be? (more uncertainty views)",
                   "Further sensitivity views"))),
        uiOutput(paste0(pre, "unc_risk")),
        numericInput(paste0(pre, "unc_target"),
                     HTML(jx("Chance of detection you want to reach",
                             "Target detection probability")),
                     value = 0.9, min = 0.01, max = 0.999, step = 0.05,
                     width = "300px"),
        uiOutput(paste0(pre, "unc_meet")),
        helpText(HTML(jx(
          paste0(
            "The left chart moves one level at a time to the low end (blue) ",
            "or the high end (orange) of its 95% range.\n",
            "The other levels stay at the average.\n",
            "Each bar shows the chance of detection of the best design for ",
            "that case, and the dashed line is the average case.\n",
            "The longest bar marks the detection chance that matters most, ",
            "so it is the best one to measure better.\n",
            "The right chart shows each level's detection chance with its ",
            "95% range."),
          paste0(
            "The left panel is a one-at-a-time sensitivity (tornado) chart.\n",
            "Each bar sets one &theta;<sub><i>i</i></sub> to its lower ",
            "(blue) or upper (orange) bound, holds the others at the ",
            "posterior mean, and reports the detection probability of the ",
            "re-optimized design.\n",
            "The dashed line is the design at the posterior means.\n",
            "The right panel shows the posterior mean and 95% credible ",
            "interval of each &theta;<sub><i>i</i></sub>.")))),
        plotOutput(paste0(pre, "unc_plot"), height = "320px"))
    })

    ## Item 2: the design above under the low and high detection chances.
    output[[paste0(pre, "unc_risk")]] <- renderUI({
      des <- tt$des()
      sc <- fill_scen()
      req(sc, ncol(sc) == length(des$n))
      lo <- p_draws(matrix(sc["lower", ], 1), des$n)
      hi <- p_draws(matrix(sc["upper", ], 1), des$n)
      p(HTML(jx(
        sprintf(paste0(
          "If the detection chances are at the low end, the design above ",
          "finds the target with a chance of %.3f, compared with %.3f as ",
          "planned.\nAt the high end, the chance is %.3f."),
          lo, des$P1, hi),
        sprintf(paste0(
          "Under the lower scenario, the design above reaches detection ",
          "%.3f, against %.3f as planned.\nUnder the upper scenario, it ",
          "reaches %.3f."), lo, des$P1, hi))))
    })

    ## Item 3: chance that the design above reaches a target.
    output[[paste0(pre, "unc_meet")]] <- renderUI({
      des <- tt$des()
      dr <- fill_draws()
      tg <- input[[paste0(pre, "unc_target")]]
      req(dr, ncol(dr) == length(des$n), is.numeric(tg), !is.na(tg))
      pv <- p_draws(dr, des$n)
      share <- 100 * mean(pv >= tg)
      q <- stats::quantile(pv, c(0.025, 0.975), names = FALSE)
      nd <- format(nrow(dr), big.mark = ",")
      p(HTML(jx(
        sprintf(paste0(
          "Across %s plausible sets of detection chances, the design above ",
          "reaches a chance of detection of %.2f in %.0f%% of them.\n",
          "Its chance of detection falls between %.3f and %.3f in 95%% of ",
          "the sets."), nd, tg, share, q[1], q[2]),
        sprintf(paste0(
          "Across %s posterior draws of &theta;, the design above reaches ",
          "detection %.2f in %.0f%% of draws.\nThe 95%% interval of its ",
          "detection probability is %.3f to %.3f."),
          nd, tg, share, q[1], q[2]))))
    })

    ## Items 5 and 6: one-level-at-a-time chart and per-level intervals.
    output[[paste0(pre, "unc_plot")]] <- renderPlot({
      s <- tt$snap()
      sc <- fill_scen()
      req(sc, ncol(sc) == s$d)
      d <- s$d
      base_des <- solve_one(s, sc["mean", ])
      req(base_des)
      base <- base_des$P1
      tor <- t(vapply(seq_len(d), function(i) {
        vapply(c("lower", "upper"), function(k) {
          th <- sc["mean", ]
          th[i] <- sc[k, i]
          x <- solve_one(s, th)
          if (is.null(x)) NA_real_ else x$P1
        }, numeric(1))
      }, numeric(2)))
      tor <- matrix(tor, nrow = d)
      op <- graphics::par(mfrow = c(1, 2), mar = c(4.5, 5.5, 3, 1))
      on.exit(graphics::par(op), add = TRUE)
      rng <- range(c(tor, base), na.rm = TRUE)
      rng <- c(max(0, rng[1] - 0.05), min(1, rng[2] + 0.05))
      y <- d:1
      graphics::plot(NA, xlim = rng, ylim = c(0.5, d + 1.2), yaxt = "n",
                     xlab = jg("Chance of detection (best design)",
                               "Detection probability (re-optimized)"),
                     ylab = "",
                     main = jg("One level at a time",
                               "One-at-a-time sensitivity"))
      graphics::axis(2, at = y, labels = paste("Level", seq_len(d)),
                     las = 1)
      for (i in seq_len(d)) {
        if (!is.na(tor[i, 1])) {
          graphics::rect(min(tor[i, 1], base), y[i] - 0.3,
                         max(tor[i, 1], base), y[i] + 0.3, border = NA,
                         col = grDevices::adjustcolor("steelblue", 0.7))
        }
        if (!is.na(tor[i, 2])) {
          graphics::rect(min(tor[i, 2], base), y[i] - 0.3,
                         max(tor[i, 2], base), y[i] + 0.3, border = NA,
                         col = grDevices::adjustcolor("darkorange", 0.7))
        }
      }
      graphics::abline(v = base, lty = 2)
      graphics::legend("top", horiz = TRUE, bty = "n", cex = 0.85,
                       fill = grDevices::adjustcolor(
                         c("steelblue", "darkorange"), 0.7),
                       border = NA,
                       legend = c(jg("low end", "lower bound"),
                                  jg("high end", "upper bound")))
      x <- seq_len(d)
      graphics::plot(x, sc["mean", ], ylim = c(0, 1), xlim = c(0.5, d + 0.5),
                     pch = 19, xaxt = "n", xlab = "Level",
                     ylab = jg("Detection chance", "\u03b8"),
                     main = jg("Detection chance by level",
                               "\u03b8 with 95% interval"))
      graphics::axis(1, at = x)
      graphics::arrows(x, sc["lower", ], x, sc["upper", ], angle = 90,
                       code = 3, length = 0.05, lty = 2)
    })
  })

  ## Three scenarios on the Single species tab (Option A).
  output$scen_section <- renderUI({
    if (!isTRUE(input$show_uncert)) return(NULL)
    if (is.null(fill_scen())) {
      return(tagList(
        h4(HTML(jx("What if the detection chances are off? (three scenarios)",
                   "Sensitivity to &theta;: mean, lower, and upper"))),
        helpText(HTML(jx(
          paste0(
            "No low and high estimates yet.\n",
            "Go to the Estimate detection chances tab, press Calculate, ",
            "choose <i>All three</i>, and press <i>Fill the Single species ",
            "tab</i>."),
          paste0(
            "No lower and upper values yet.\n",
            "On the Estimate detection chances tab, press Calculate, choose ",
            "<i>All three</i>, and press <i>Fill the Single species ",
            "tab</i>."))))))
    }
    tagList(
      h4(HTML(jx("What if the detection chances are off? (three scenarios)",
                 "Sensitivity to &theta;: mean, lower, and upper"))),
      helpText(HTML(jx(
        paste0(
          "These rows come from the Estimate detection chances tab.\n",
          "Each row gives the best design if the detection chances equal the ",
          "average, the low end of the 95% range, or the high end.\n",
          "The last column shows the chance of detection you would get from ",
          "the design for the average if that row were true.\n",
          "Setting every level to its low end at once is more extreme than ",
          "a 95% range on the result.\n",
          "Costs and the budget come from the last Calculate.\n",
          "For a fuller treatment, use <code>allocate_uncertain()</code> in ",
          "the multiDetectR package."),
        paste0(
          "Each row solves the allocation with &theta; set to the posterior ",
          "mean, the lower bound, or the upper bound sent from the Estimate ",
          "tab.\n",
          "The last column evaluates the mean design under that row's ",
          "&theta;.\n",
          "Setting every level to its bound at once is more extreme than a ",
          "95% interval on the result.\n",
          "Costs and the budget come from the last Calculate.\n",
          "Use <code>allocate_uncertain()</code> for the simulation-based ",
          "version.")))),
      tableOutput("scen_table")
    )
  })

  output$scen_table <- renderTable({
    sc <- fill_scen()
    s <- snap()
    req(sc, length(s$theta) == s$d)
    validate(need(ncol(sc) == s$d, paste0(
      "The three scenarios have ", ncol(sc), " levels, but this tab has ",
      s$d, ". Send them again from the Estimate tab.")))
    validate(need(!(s$goal == "count" && s$constraint != "budget"),
                  "Use a budget with the count goal."))
    if (any(s$fixed > 0)) {
      des <- scen_des()
      validate(need(des, paste0(
        "The three scenarios could not be solved here. Check that the ",
        "budget buys at least one unit at level 1.")))
      out <- scen_summary(des, sc)
      out[[jx("Detection of the average design",
              "Detection of the mean design")]] <- sprintf("%.3f", vapply(
        c("mean", "lower", "upper"),
        function(k) p_draws(matrix(sc[k, ], 1), des$mean$n), numeric(1)))
      return(out)
    }
    est_df <- data.frame(mean = sc["mean", ], lower = sc["lower", ],
                         upper = sc["upper", ])
    res <- tryCatch(
      allocate_scenarios(
        est_df, s$cost, goal = s$goal,
        budget = if (s$constraint == "budget") s$budget,
        P_target = if (s$constraint != "budget") s$P_target,
        integer = isTRUE(s$integer)),
      error = function(e) validate(need(FALSE, solve_error_text(e))))
    tab <- res$table
    ncols <- paste0("n", seq_len(s$d))
    out <- data.frame(
      Scenario = c(jx("Average (mean)", "Posterior mean"),
                   jx("Low end of the 95% range", "Lower 95% bound"),
                   jx("High end of the 95% range", "Upper 95% bound")),
      theta = apply(sc, 1, function(v) paste(format(v, trim = TRUE),
                                             collapse = ", ")),
      n = apply(tab[, ncols, drop = FALSE], 1, function(v) {
        paste(format(round(v, 1), trim = TRUE, drop0trailing = TRUE),
              collapse = ", ")
      }),
      P1 = sprintf("%.3f", tab$P1),
      C = sprintf("%.0f", tab$C),
      Pm = sprintf("%.3f", tab$P1_mean_design),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    names(out) <- c(
      "Scenario",
      jx("Detection chances", "&theta; per level"),
      jx("Number to take, by level", "<i>n</i> per level"),
      jx("Chance of detection", "Detection"),
      jx("Cost", "Cost"),
      jx("Detection of the average design", "Detection of the mean design"))
    out
  }, sanitize.text.function = identity, sanitize.colnames.function = identity,
     align = "lllrrr")

  output$e_download_script <- downloadHandler(
    filename = function() "multidetectr_estimate_theta.R",
    content = function(file) {
      cts <- e_snap()$counts
      writeLines(build_estimate_script(cts$successes, cts$trials), file)
    }
  )

  ## ---- Zero-truncated replicate calculator ------------------------------
  ## One row per positive parent unit: replicates that detected the target
  ## (successes) and replicates run (trials). See estimate_p_truncated().
  z_example <- data.frame(successes = c(3, 2, 4, 1, 3, 2), trials = rep(6, 6))
  z_counts <- reactiveVal(z_example)
  z_tick <- reactiveVal(0)

  ## Keep existing rows when the number of units changes; new rows start at
  ## one success in six trials.
  observeEvent(input$z_n, {
    req(input$z_n)
    n <- input$z_n
    old <- z_counts()
    new <- data.frame(successes = rep(1, n), trials = rep(6, n))
    keep <- seq_len(min(nrow(old), n))
    new$successes[keep] <- old$successes[keep]
    new$trials[keep] <- old$trials[keep]
    z_counts(new)
  }, ignoreInit = TRUE)

  observeEvent(input$z_example, {
    z_counts(z_example)
    updateSliderInput(session, "z_n", value = nrow(z_example))
  })

  output$z_table <- DT::renderDT({
    z_tick()
    cts <- z_counts()
    req(cts)
    df <- data.frame(paste("Unit", seq_len(nrow(cts))), cts$successes,
                     cts$trials)
    colnames(df) <- c(jx("Positive unit", "Parent"),
                      jx("Successes", "Positive replicates (<i>k</i>)"),
                      jx("Trials", "Replicates run (<i>n</i>)"))
    DT::datatable(df, rownames = FALSE, escape = FALSE,
                  editable = list(target = "cell",
                                  disable = list(columns = 0)),
                  options = list(dom = "t", paging = FALSE, ordering = FALSE))
  }, server = TRUE)

  observeEvent(input$z_table_cell_edit, {
    info <- input$z_table_cell_edit
    cts <- z_counts()
    val <- suppressWarnings(as.numeric(info$value))
    j <- info$col   # 0 = unit label, 1 = successes, 2 = trials
    ok <- j %in% c(1, 2) && info$row <= nrow(cts) && !is.na(val) &&
      val == round(val) && val >= 1
    if (!ok) {
      showNotification("Enter a whole number of at least 1.",
                       type = "warning", duration = 6)
      z_tick(z_tick() + 1)
      return()
    }
    if (j == 1) cts$successes[info$row] <- val else cts$trials[info$row] <- val
    if (cts$successes[info$row] > cts$trials[info$row]) {
      showNotification(paste0(
        "Successes cannot be more than trials. Unit ", info$row, " has ",
        cts$successes[info$row], " successes in ", cts$trials[info$row],
        " trials, so the edit was not kept."), type = "warning", duration = 8)
      z_tick(z_tick() + 1)
      return()
    }
    z_counts(cts)
  })

  z_snap <- eventReactive(input$z_calc, {
    list(counts = z_counts())
  }, ignoreNULL = FALSE)

  z_est <- reactive({
    cts <- z_snap()$counts
    tryCatch(estimate_p_truncated(cts$successes, cts$trials),
             error = function(e) validate(need(FALSE, conditionMessage(e))))
  })

  output$z_stale_note <- renderUI({
    s <- z_snap()
    if (!isTRUE(all.equal(z_counts(), s$counts, check.attributes = FALSE))) {
      div(style = "color:#b30000; font-size:0.9em; margin-top:6px;",
          HTML("Inputs have changed. Press <b>Calculate</b> to update the results."))
    } else {
      div(style = "color:#0a7d0a; font-size:0.9em; margin-top:6px;",
          "Results are up to date.")
    }
  })

  output$z_results <- renderTable({
    est <- z_est()
    out <- data.frame(
      c(jx("Replicate detection chance (corrected)",
           "Zero-truncated estimate of <i>p</i>"),
        jx("95% range", "95% profile-likelihood interval"),
        jx("Successes divided by trials (too high)",
           "Naive estimate (&Sigma;<i>k</i> / &Sigma;<i>n</i>)"),
        jx("Positive units used", "Positive parents")),
      c(sprintf("%.3f", est$estimate),
        sprintf("%.3f to %.3f", est$lower, est$upper),
        sprintf("%.3f", est$naive),
        as.character(est$n_parents)),
      check.names = FALSE)
    names(out) <- c("", jx("Value", "Value"))
    out
  }, sanitize.text.function = identity, sanitize.colnames.function = identity,
     align = "lr")

  output$z_notes <- renderUI({
    est <- z_est()
    if (!length(est$warnings)) return(NULL)
    div(style = "color:#b30000; margin-top:6px;",
        lapply(est$warnings, function(w) p(w)))
  })

  ## Send the estimate to one level of the Single species tab.
  observeEvent(input$z_fill, {
    est <- tryCatch(z_est(), error = function(e) NULL)
    lv <- input$z_level
    if (is.null(est)) {
      showNotification("Press Calculate first, and fix any message.",
                       type = "warning", duration = 8)
      return()
    }
    if (est$boundary != "none") {
      showNotification(paste0("The estimate is at its limit (0 or 1), so it ",
                              "was not sent. See the note under the results."),
                       type = "warning", duration = 8)
      return()
    }
    if (is.null(lv) || is.na(lv) || lv < 1 || lv != round(lv) ||
          is.null(input$d) || lv > input$d) {
      showNotification(paste0("Choose a level between 1 and the number of ",
                              "levels on the Single species tab (now ",
                              input$d, ")."),
                       type = "warning", duration = 8)
      return()
    }
    updateNumericInput(session, paste0("theta_", lv),
                       value = round(min(max(est$estimate, 0.001), 0.999), 3))
    ## A single value replaces any low and high scenarios sent earlier.
    fill_scen(NULL)
    fill_draws(NULL)
    updateCheckboxInput(session, "show_uncert", value = FALSE)
    showNotification(sprintf(paste0(
      "Sent %.3f to level %d of the Single species tab. Press Calculate ",
      "there to use it."), est$estimate, lv), type = "message", duration = 8)
  })

  ## Send the estimates to the Single species tab (the only tab that takes
  ## them; the multispecies tab needs per-target values and has no
  ## uncertainty).
  observeEvent(input$e_fill, {
    est <- tryCatch(e_est(), error = function(e) NULL)
    if (is.null(est)) {
      showNotification(paste0("Press Calculate first, and fix any message ",
                              "under the table."),
                       type = "warning", duration = 8)
      return()
    }
    is_all <- identical(input$e_fill_stat, "all")
    stat <- if (is_all) "mean" else input$e_fill_stat
    clamp <- function(v) round(pmin(pmax(v, 0.001), 0.999), 3)
    vals <- clamp(est[[stat]])
    d <- length(vals)
    fill_scen(if (is_all) {
      rbind(mean = clamp(est$mean), lower = clamp(est$lower),
            upper = clamp(est$upper))
    } else NULL)
    fill_draws(if (is_all) {
      dr <- vapply(seq_len(nrow(est)), function(i) {
        stats::rbeta(2000, est$alpha[i], est$beta[i])
      }, numeric(2000))
      matrix(pmin(pmax(dr, 1e-6), 1 - 1e-6), ncol = nrow(est))
    } else NULL)
    ## Off by default; on once the three values have been sent.
    updateCheckboxInput(session, "show_uncert", value = is_all)
    updateSliderInput(session, "d", value = d)
    fill_queue(list(theta = vals, tabs = "main"))
    showNotification(
      paste0("Sent ", d, " detection chance", if (d == 1L) "" else "s",
             " to the Single species tab. Press Calculate there to use ",
             "them."),
      type = "message", duration = 8)
  })

  ## Apply a queued fill once the target inputs exist and the depth matches.
  ## A tab that has not been opened yet keeps the request until it renders.
  observe({
    q <- fill_queue()
    req(q)
    d <- length(q$theta)
    done <- character(0)
    dyn <- list(main = c("d", "theta_"))
    for (tab in intersect(q$tabs, names(dyn))) {
      ids <- paste0(dyn[[tab]][2], seq_len(d))
      ready <- identical(as.integer(input[[dyn[[tab]][1]]]), as.integer(d)) &&
        all(vapply(ids, function(id) !is.null(input[[id]]), logical(1)))
      if (isTRUE(ready)) {
        for (i in seq_len(d)) {
          updateNumericInput(session, ids[i], value = q$theta[i])
        }
        done <- c(done, tab)
      }
    }
    if (length(done)) {
      q$tabs <- setdiff(q$tabs, done)
      fill_queue(if (length(q$tabs)) q else NULL)
    }
  })
}

## Plain message for a failed solve. A budget too small to buy one
## outermost unit surfaces as "n (counts) must be positive", which does not
## tell the user what to change.
solve_error_text <- function(e) {
  msg <- conditionMessage(e)
  if (grepl("(counts) must be positive", msg, fixed = TRUE) ||
        grepl("too small to buy even one", msg, fixed = TRUE)) {
    paste0("Could not solve: the budget is too small to buy even one unit ",
           "at level 1. Raise the budget, or lower the cost per unit at ",
           "level 1.")
  } else {
    paste("Could not solve:", msg)
  }
}

## Level names for tables: plain wording, then the technical wording.
level_names <- function(d) {
  vapply(seq_len(d), function(i) {
    p <- if (d == 1L) "" else if (i == 1L) ", outermost unit" else
      if (i == d) ", innermost unit" else ""
    t <- if (d == 1L) "" else if (i == 1L) " (outermost)" else
      if (i == d) " (innermost)" else ""
    jx(paste0("Level ", i, p), paste0("Level ", i, t))
  }, character(1))
}

## Results table for the Beta estimate, shared by the Overview example and the
## calculator so both show the same columns.
theta_table <- function(est, level_text) {
  out <- data.frame(level_text,
                    as.character(est$successes), as.character(est$trials),
                    est$mean, est$median, est$lower, est$upper)
  names(out) <- c("Level",
                  jx("Successes", "Successes (<i>x</i>)"),
                  jx("Trials", "Trials (<i>n</i>)"),
                  jx("Average (mean)", "Posterior mean"),
                  jx("Middle value (median)", "Posterior median"),
                  jx("95% range: low", "Lower 95% bound"),
                  jx("95% range: high", "Upper 95% bound"))
  out
}

## Assemble a runnable script for the rough Beta estimate.
build_estimate_script <- function(successes, trials) {
  c(
    "# Reproducible script generated by the multiDetectR Shiny app (rough Beta estimate).",
    "library(multiDetectR)",
    "",
    "# Counts at each level, from the outermost unit (level 1) to the innermost.",
    paste0("successes <- c(", paste(signif(successes, 6), collapse = ", "), ")"),
    paste0("trials    <- c(", paste(signif(trials, 6), collapse = ", "), ")"),
    "",
    "# Flat Beta(1, 1) prior and a 95% credible interval.",
    "est <- estimate_theta(successes, trials, prior = c(1, 1), level = 0.95)",
    "est",
    "plot(est)"
  )
}

## Branch column labels (branch names, or indices if unnamed).
names_or_index <- function(p) {
  cn <- colnames(p)
  if (is.null(cn)) paste0("branch_", seq_len(ncol(p))) else cn
}

## Assemble a runnable script for a branches (methods/places) allocation.
## Emits the intuitive inputs (per-unit detection probability and unit cost) and
## the conversion to the hazard-per-dollar rate, so the script matches the app.
build_branches_script <- function(prob, cost, budget) {
  nt <- nrow(prob)
  row_txt <- vapply(seq_len(nt), function(t) {
    sprintf("  c(%s)", paste(signif(prob[t, ], 6), collapse = ", "))
  }, character(1))
  prob_txt <- paste0("rbind(\n", paste(row_txt, collapse = ",\n"), "\n)")
  c(
    "# Reproducible script generated by the multiDetectR Shiny app (branches).",
    "library(multiDetectR)",
    "",
    "# Per-unit detection probability (rows = targets, columns = branches)",
    paste0("prob <- ", prob_txt),
    "# Cost of one unit of each branch",
    paste0("cost <- c(", paste(signif(cost, 6), collapse = ", "), ")"),
    "",
    "# Convert to the hazard-per-dollar rate the rule uses:",
    "#   one unit of branch k costs cost[k] and gives hazard -log(1 - prob)",
    "rate <- sweep(-log1p(-prob), 2, cost, \"/\")",
    "",
    sprintf("branches <- allocate_branches(rate = rate, budget = %s)",
            signif(budget, 6)),
    "str(branches)"
  )
}

## Assemble a runnable script string reproducing the current design.
build_script <- function(theta, cost, goal, constraint, budget, P_target,
                         integer, enumerate) {
  theta_txt <- paste0("c(", paste(signif(theta, 6), collapse = ", "), ")")
  cost_txt <- paste0("c(", paste(signif(cost, 6), collapse = ", "), ")")
  call_txt <- if (isTRUE(enumerate) && constraint == "budget") {
    sprintf(paste0("enumerate_designs(theta = theta, cost = cost, ",
                   "budget = %s, goal = \"%s\")"),
            signif(budget, 6), goal)
  } else if (constraint == "budget") {
    sprintf(paste0("allocate(theta = theta, cost = cost, goal = \"%s\", ",
                   "budget = %s, integer = %s)"),
            goal, signif(budget, 6), as.character(integer))
  } else {
    sprintf(paste0("allocate(theta = theta, cost = cost, goal = \"%s\", ",
                   "P_target = %s, integer = %s)"),
            goal, signif(P_target, 6), as.character(integer))
  }
  c(
    "# Reproducible script generated by the multiDetectR Shiny app.",
    "# install.packages('multiDetectR')  # or install from the USGS release",
    "library(multiDetectR)",
    "",
    paste0("theta <- ", theta_txt),
    paste0("cost  <- ", cost_txt),
    "",
    paste0("design <- ", call_txt),
    "print(design)",
    "summary(design)",
    "plot(design)",
    "optimality_identity(design)"
  )
}

## Assemble a runnable script for a per-level fixed-plus-per-unit-cost design.
build_fixed_cost_script <- function(theta, cost, fixed, goal, constraint,
                                    budget, P_target, integer) {
  theta_txt <- paste0("c(", paste(signif(theta, 6), collapse = ", "), ")")
  cost_txt <- paste0("c(", paste(signif(cost, 6), collapse = ", "), ")")
  fixed_txt <- paste0("c(", paste(signif(fixed, 6), collapse = ", "), ")")
  call_txt <- if (constraint == "budget") {
    sprintf(paste0("allocate_fixed_cost(theta = theta, cost = cost, ",
                   "fixed = fixed, goal = \"%s\", budget = %s, integer = %s)"),
            goal, signif(budget, 6), as.character(integer))
  } else {
    sprintf(paste0("allocate_fixed_cost(theta = theta, cost = cost, ",
                   "fixed = fixed, goal = \"%s\", P_target = %s, integer = %s)"),
            goal, signif(P_target, 6), as.character(integer))
  }
  c(
    "# Reproducible script generated by the multiDetectR Shiny app (fixed cost).",
    "library(multiDetectR)",
    "",
    "# cost is the per-unit (marginal) cost at each level; fixed is the",
    "# one-time cost at each level, paid once per unit of the level above.",
    paste0("theta <- ", theta_txt),
    paste0("cost  <- ", cost_txt),
    paste0("fixed <- ", fixed_txt),
    "",
    paste0("design <- ", call_txt),
    "print(design)",
    "summary(design)"
  )
}

## Assemble a runnable script for an assemblage design.
build_assemblage_script <- function(theta, weight, cost, budget, integer) {
  d <- ncol(theta)
  nt <- nrow(theta)
  rn <- rownames(theta)
  if (is.null(rn)) rn <- paste0("target_", seq_len(nt))
  ## Build the theta matrix row by row for readability.
  row_txt <- vapply(seq_len(nt), function(t) {
    sprintf("  %-18s = c(%s)", paste0("\"", rn[t], "\""),
            paste(signif(theta[t, ], 6), collapse = ", "))
  }, character(1))
  theta_txt <- paste0("rbind(\n", paste(row_txt, collapse = ",\n"), "\n)")
  c(
    "# Reproducible script generated by the multiDetectR Shiny app (assemblage).",
    "library(multiDetectR)",
    "",
    paste0("theta <- ", theta_txt),
    paste0("weight <- c(", paste(signif(weight, 6), collapse = ", "), ")"),
    paste0("cost   <- c(", paste(signif(cost, 6), collapse = ", "), ")"),
    "",
    sprintf(paste0("design <- allocate_assemblage(theta, cost, budget = %s, ",
                   "weight = weight, integer = %s)"),
            signif(budget, 6), as.character(integer)),
    "print(design)",
    "summary(design)"
  )
}

shinyApp(ui, server)
