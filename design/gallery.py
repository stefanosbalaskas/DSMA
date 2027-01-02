from pathlib import Path
import re
from selenium import webdriver
from selenium.webdriver.common.by import By
from selenium.webdriver.common.keys import Keys
from selenium.webdriver.support.ui import WebDriverWait

# A guide can cite older validation data, but its installation command must be current.
root = Path(__file__).resolve().parents[1]
version = re.search(r"^Version: (\S+)", (root / "DESCRIPTION").read_text(), re.M).group(1)
for page in ("README.md", "pkgdown/index.md", "vignettes/articles/first-steps.Rmd"):
    refs = re.findall(r'install_github\("stefanosbalaskas/DSMA@([^"]+)"\)', (root / page).read_text(encoding="utf-8"))
    assert refs and set(refs) <= {"*release", "v" + version}, (page, refs, version)

options = webdriver.ChromeOptions()
options.add_argument("--headless")
options.add_argument("--no-sandbox")
with webdriver.Chrome(options=options) as browser:
    def contrast():
        nav=browser.find_element(By.CSS_SELECTOR,"nav.navbar")
        def luminance(rgb):
            r,g,b=[int(x)/255 for x in re.findall(r"\d+",rgb)[:3]]
            return sum(w*(x/12.92 if x<=.04045 else ((x+.055)/1.055)**2.4)
                       for w,x in zip((.2126,.7152,.0722),(r,g,b)))
        bg=luminance(nav.value_of_css_property("background-color"))
        visible=[el for el in nav.find_elements(By.CSS_SELECTOR,".navbar-brand,.nav-link,.nav-text") if el.is_displayed()]
        assert len(visible)>=7,len(visible)
        ratios=[(luminance(el.value_of_css_property("color"))+.05)/(bg+.05) for el in visible]
        print("Header contrast",browser.current_url,round(min(ratios),2),[el.text for el in visible])
        assert min(ratios)>=4.5
    for width in (1440,1024):
        browser.set_window_size(width,900)
        browser.get("http://localhost:8383/index.html")
        contrast()
        print("Header / intro dimensions",browser.find_element(By.CSS_SELECTOR,"nav.navbar").rect,browser.find_element(By.CSS_SELECTOR,".ds-hero").rect)
        assert browser.execute_script("const r=document.querySelector('.ds-hero').getBoundingClientRect();return r.top>=document.querySelector('nav.navbar').getBoundingClientRect().bottom && r.top<120 && r.width>innerWidth*.8")
        assert browser.find_element(By.CSS_SELECTOR,'.ds-actions a[href="#install-in-r"]').is_displayed()
        assert browser.find_element(By.ID,"install-in-r").is_displayed()
        cards=browser.find_elements(By.CSS_SELECTOR,".ds-grid a")
        assert len({c.rect["x"] for c in cards})==3 and len({c.rect["y"] for c in cards})==2,[c.rect for c in cards]
        print("Verified three desktop columns and two rows",width)
        browser.find_element(By.CSS_SELECTOR,'[data-score="MAE"]').click()
        assert [x.text for x in browser.find_elements(By.CSS_SELECTOR,".ds-bar b")]==["1.27","0.98"]
        browser.find_element(By.CSS_SELECTOR,'[data-score="RMSE"]').click()
        assert [x.text for x in browser.find_elements(By.CSS_SELECTOR,".ds-bar b")]==["0.48","3.06"]
        browser.execute_script("window.scrollTo(0,document.documentElement.scrollHeight)")
        WebDriverWait(browser,4).until(lambda b:b.execute_script("return scrollY>100"))
        assert browser.execute_script("return document.querySelector('nav.navbar').getBoundingClientRect().top>=0")
    browser.set_window_size(1366,900)
    browser.get("http://localhost:8383/articles/index.html")
    finder=browser.find_element(By.ID,"guide-search")
    print("Guide index",browser.find_element(By.CSS_SELECTOR,"main").text[:750])
    assert len(browser.find_elements(By.CSS_SELECTOR,"main .ds-guide-topic"))==7
    assert "47 matching guides" in browser.find_element(By.CSS_SELECTOR,"main").text
    assert browser.find_element(By.CSS_SELECTOR,'main a[href$="optimal.html"]').is_displayed()
    finder.send_keys("first analysis")
    assert browser.find_element(By.CSS_SELECTOR,'main a[href$="first-steps.html"]').is_displayed()
    assert not browser.find_element(By.CSS_SELECTOR,'main a[href$="stress.html"]').is_displayed()
    finder.send_keys(Keys.ESCAPE)
    assert browser.find_element(By.CSS_SELECTOR,'main a[href$="stress.html"]').is_displayed()
    print("Guide filter verified")
    for page in ("reference/index.html","articles/gallery.html"):
        browser.get("http://localhost:8383/"+page)
        contrast()
    note = browser.find_element(By.ID,"se-note")
    WebDriverWait(browser,10).until(lambda _: "600 rows" in note.text)
    for key, expected in [("people",620),("stimuli",651)]:
        browser.find_element(By.ID,key).send_keys(Keys.ARROW_RIGHT)
        WebDriverWait(browser,5).until(lambda _: str(expected)+" rows" in note.text)
        print(note.text)
    browser.set_window_size(390,844)
    assert note.is_displayed()

    result = browser.find_element(By.ID,"shock-result")
    assert "Floor: 0.10" in result.text
    browser.find_element(By.ID,"shock-level").send_keys(Keys.ARROW_RIGHT)
    WebDriverWait(browser,5).until(lambda _: "Floor: 0.11" in result.text)
    print(result.text)

    decision = browser.find_element(By.ID,"decision")
    assert "Margin 5 pp" in decision.text and "clears margin" in decision.text
    browser.find_element(By.ID,"margin").send_keys(Keys.END)
    assert "Margin 30 pp" in decision.text and "clears margin" not in decision.text
    print(decision.text)

    pattern = browser.find_element(By.ID,"pattern")
    assert "48 ratings" in pattern.text
    browser.find_element(By.ID,"omit").send_keys(Keys.END)
    assert "38 ratings" in pattern.text and "NaN" not in pattern.text
    assert len(browser.find_elements(By.CSS_SELECTOR,"#cells span")) == 48
    print(pattern.text)

    cutoff = browser.find_element(By.ID,"cook-cut")
    report = browser.find_element(By.ID,"cook-list")
    assert "0.125" in report.text
    cutoff.send_keys(Keys.HOME)
    assert "32 flagged at 0.000" in report.text
    cutoff.send_keys(Keys.END)
    assert "0 flagged at 1.000" in report.text
    print(report.text)

    from selenium.webdriver.support.ui import Select
    metric = Select(browser.find_element(By.ID,"metric18"))
    ranking = browser.find_element(By.ID,"ranking18")
    for choice in ("RMSE","MAE","AIC","BIC"):
        metric.select_by_visible_text(choice)
        assert ranking.text.startswith(choice+" · lowest")
        assert ranking.text.count("interval coverage")==3
        print(ranking.text.splitlines()[0])

    browser.get("http://localhost:8383/dashboard.html")
    select19=Select(browser.find_element(By.ID,"table19"))
    select19.select_by_visible_text("intervals")
    field=browser.find_element(By.ID,"find19")
    field.send_keys("Pooled")
    assert browser.find_element(By.ID,"count19").text=="1 row"
    field.clear()
    field.send_keys(Keys.ESCAPE)
    browser.find_element(By.CSS_SELECTOR,"section:not([hidden]) th:nth-child(2) button").click()
    print("Dashboard selection, filtering and sorting verified")

    browser.execute_cdp_cmd("Emulation.setDeviceMetricsOverride",dict(width=320,height=820,deviceScaleFactor=1,mobile=True))
    browser.get("http://localhost:8383/index.html")
    cards=browser.find_elements(By.CSS_SELECTOR,".ds-grid a")
    assert len(cards)==6 and len({c.rect['x'] for c in cards})==1
    toggle=browser.find_element(By.CSS_SELECTOR,".navbar-toggler")
    toggle.click()
    WebDriverWait(browser,5).until(lambda b:b.find_elements(By.CSS_SELECTOR,"#navbar.show"))
    contrast()
    toggle.click()
    WebDriverWait(browser,5).until(lambda b:not b.find_element(By.ID,"navbar").is_displayed())
    print("Mobile navigation verified")
    assert browser.execute_script("return document.documentElement.scrollWidth <= 321")
    assert browser.execute_script("return getComputedStyle(document.querySelector('.ds-grid')).display")=="grid"
    browser.get("http://localhost:8383/articles/gallery.html")
    box=browser.find_element(By.ID,"ds-search")
    assert len(browser.find_elements(By.CSS_SELECTOR,"#ds-links a"))>=17
    box.send_keys("population mean")
    assert browser.find_element(By.ID,"ds-count").text=="1 matching question"
    box.send_keys(Keys.ENTER)
    WebDriverWait(browser,5).until(lambda _: "#" in browser.current_url)
    control=browser.find_element(By.ID,"ds-var")
    control.send_keys(Keys.END)
    assert "2.718" in browser.find_element(By.ID,"ds-read").text
    control.send_keys(Keys.HOME)
    assert "1.000" in browser.find_element(By.ID,"ds-read").text
    assert browser.execute_script("return document.getElementById('ds-search').getBoundingClientRect().right<=320")
    print("Mobile homepage, keyboard gallery search and population means verified")

    slider=browser.find_element(By.ID,"limit27")
    out=browser.find_element(By.ID,"out27")
    assert [el.text for el in browser.find_elements(By.CSS_SELECTOR,".test27 strong")]==["Wald","Satterthwaite","Kenward-Roger"]
    assert "1 of 3" in out.text,out.text
    slider.send_keys(Keys.HOME)
    assert "3 of 3" in out.text
    slider.send_keys(Keys.END)
    assert "0 of 3" in out.text
    assert browser.execute_script("return document.getElementById('limit27').getBoundingClientRect().right<=321")
    print("Margin control verified")

    unit=browser.find_element(By.ID,"unit28")
    for key,name in [(Keys.END,"Crossed"),(Keys.HOME,"Rows")]:
        unit.send_keys(key)
        unit.send_keys(Keys.ENTER)
        assert [x.text.split()[0] for x in browser.find_elements(By.CSS_SELECTOR,".band28") if x.is_displayed()]==[name]
    print("Resampling gallery verified")

    menu=browser.find_element(By.ID,"metric29")
    for key,value in [(Keys.END,"3.83%"),(Keys.HOME,"93.36%")]:
        menu.send_keys(key)
        menu.send_keys(Keys.ENTER)
        assert browser.find_elements(By.CSS_SELECTOR,"#bars29 b")[-1].text==value
    print("Comparative gallery verified")

    menu=browser.find_element(By.ID,"cost30")
    for key,label in [(Keys.END,"AIC"),(Keys.HOME,"CV shortlist")]:
        menu.send_keys(key)
        menu.send_keys(Keys.ENTER)
        assert label in browser.find_element(By.ID,"best30").text
    print("Cost sensitivity verified")
    from selenium.webdriver.support.ui import Select
    Select(browser.find_element(By.ID,"ds-person")).select_by_value("8")
    assert "P8 sees A8, A1, A2" in browser.find_element(By.ID,"ds-pairs").text
    assert len(browser.find_elements(By.CSS_SELECTOR,"#ds-edges line"))==24
