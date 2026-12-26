from selenium import webdriver
from selenium.webdriver.common.by import By
from selenium.webdriver.common.keys import Keys
from selenium.webdriver.support.ui import WebDriverWait

options = webdriver.ChromeOptions()
options.add_argument("--headless")
options.add_argument("--no-sandbox")
with webdriver.Chrome(options=options) as browser:
    browser.get("http://localhost:8383/articles/gallery.html")
    note = browser.find_element(By.ID,"se-note")
    WebDriverWait(browser,10).until(lambda _: "600 rows" in note.text)
    for key, expected in [("people",620),("stimuli",651)]:
        browser.find_element(By.ID,key).send_keys(Keys.ARROW_RIGHT)
        WebDriverWait(browser,5).until(lambda _: str(expected)+" rows" in note.text)
        print(note.text)
    browser.set_window_size(390,844)
    assert note.is_displayed()
